"""Powder patterns with instrument physics, and tools for measured patterns (ADR-0055 B, C1, C2).

The pattern comes from MolForge's own kinematic sum over every reciprocal-lattice point (ADR-0038's
:func:`scattering.direct_peaks`, which reproduces pymatgen's intensities), because each item below needs the
reflections one by one:

* **Radiation:** X-ray (atomic form factors, Lorentz-polarisation (1 + cos² 2θ)/(sin² θ cos θ)) or neutron
  (coherent lengths of Sears 1992, Lorentz factor only), with ADR-0038's deuterate option.
* **Kα doublet:** Kα2 at the tube's Kα2 wavelength (pymatgen's table) and half Kα1's intensity.
* **Debye–Waller:** I × exp(−2 B s²), s = sin θ/λ, per site: B = 8π² U from a CIF's U_iso/B_iso, per element, or
  from an MD run (B = 8π² ⟨u²⟩, ⟨u²⟩ the mean-square displacement along one axis about each atom's mean position).
* **Preferred orientation:** March–Dollase, P(α) = (r² cos² α + sin² α / r)^(−3/2), α between a reflection's
  normal and the chosen (hkl) normal (Dollase 1986, J. Appl. Cryst. 19, 267). r < 1: plates with that normal
  facing the beam, r > 1: needles.
* **Widths:** instrumental, constant or Caglioti, FWHM² = U tan² θ + V tan θ + W (Caglioti, Paoletti and Ricci
  1958, Nucl. Instrum. 3, 223); crystallite size K λ / (L cos θ) (Scherrer, K 0.9); microstrain 4 ε tan θ. They
  are added in quadrature (stated: a Gaussian approximation).
* **Zero shift** and a **Chebyshev background**.

Measured patterns: :func:`fit_peaks` (pseudo-Voigt + local line per peak), :func:`williamson_hall` (size and
strain from the widths, β cos θ = K λ / L + 4 ε sin θ, after removing the instrumental width), :func:`refine_cell`
(lattice parameters fitted to measured peak positions, hkl from the model, within the crystal system: a
Pawley-type position fit, not Rietveld), :func:`crystallinity` (a semicrystalline pattern split into a crystalline
pattern and an amorphous halo, e.g. one from an MD box) and :func:`segal_index` (cellulose, Segal et al. 1959,
Text. Res. J. 29, 786). :func:`lab_curve` turns an MD box's S(q) into a lab 2θ curve.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import scattering as sc
from .scattering import Pattern, ScatteringError

KA2_RATIO = 0.5


@dataclass
class PowderSettings:
    wavelength: str | float = "CuKa1"
    ka2: bool = False                       # add Kα2 (only for a named Kα1 wavelength)
    two_theta: tuple = (5.0, 60.0)
    step: float = 0.02
    radiation: str = "xray"
    deuterate: bool = False
    eta: float = 0.5                        # pseudo-Voigt Lorentzian fraction
    fwhm: float = 0.1                       # constant instrumental FWHM, ° 2θ (ignored with caglioti)
    caglioti: tuple | None = None           # (U, V, W), °²
    size_nm: float = 0.0                    # crystallite size (0: none)
    strain: float = 0.0                     # microstrain ε (e.g. 0.002)
    zero_shift: float = 0.0                 # ° 2θ, added to every peak
    background: tuple = ()                  # Chebyshev coefficients over the range
    b_iso: dict | np.ndarray | None = None  # per element {"C": 1.5} or per site array, Å²
    preferred: tuple | None = None          # ((h, k, l), r)
    merge_tol: float = 1e-4                 # ° 2θ: reflections closer than this are one peak


def _ka2_of(name) -> float | None:
    if not isinstance(name, str) or not name.endswith("Ka1"):
        return None
    from pymatgen.analysis.diffraction.xrd import WAVELENGTHS
    return WAVELENGTHS.get(name[:-1] + "2")


def _structure(structure):
    return structure.pymatgen() if hasattr(structure, "pymatgen") else structure


# ---------------------------------------------------------------------------------------------------- reflections
def reflections(structure, wavelength: float, two_theta=(5.0, 60.0)) -> dict:
    """Every reciprocal-lattice point with 2θ in range: hkl, the reciprocal vector (Cartesian, 1/Å, no 2π), d, 2θ."""
    st = _structure(structure)
    lo, hi = two_theta
    rec = st.lattice.reciprocal_lattice_crystallographic
    s_max = 2 * np.sin(np.radians(hi) / 2) / wavelength
    pts = rec.get_points_in_sphere([[0, 0, 0]], [0, 0, 0], s_max)
    hkl = np.array([np.round(p[0]).astype(int) for p in pts] if pts else np.zeros((0, 3)), int).reshape(-1, 3)
    g = np.array([p[1] for p in pts], float)
    keep = g > 1e-10
    hkl, g = hkl[keep], g[keep]
    tt = 2 * np.degrees(np.arcsin(np.clip(g * wavelength / 2, 0, 1)))
    m = (tt >= lo) & (tt <= hi)
    hkl, g, tt = hkl[m], g[m], tt[m]
    gvec = hkl @ rec.matrix
    return {"hkl": hkl, "gvec": gvec, "d": 1 / g, "two_theta": tt}


def site_b(structure, b_iso) -> np.ndarray:
    """B per site (Å²) from a per-element dict, a per-site array, or None (zeros)."""
    st = _structure(structure)
    n = len(st)
    if b_iso is None:
        return np.zeros(n)
    if isinstance(b_iso, dict):
        return np.array([float(b_iso.get(s.specie.symbol, 0.0)) for s in st])
    b = np.asarray(b_iso, float)
    if b.shape != (n,):
        raise ScatteringError(f"{len(b)} B values for {n} sites")
    return b


def b_from_cif(path) -> np.ndarray | None:
    """B = 8π² U_iso (or B_iso as given) per site of the structure pymatgen reads from ``path``, matched by site
    label; None if the CIF has neither column."""
    from pymatgen.io.cif import CifParser
    p = CifParser(str(path))
    st = p.parse_structures(primitive=False)[0]
    data = next(iter(p.as_dict().values()))
    labels = data.get("_atom_site_label")
    u = data.get("_atom_site_U_iso_or_equiv")
    b = data.get("_atom_site_B_iso_or_equiv")
    if labels is None or (u is None and b is None):
        return None

    def num(v):
        try:
            return float(str(v).split("(")[0])
        except ValueError:
            return np.nan
    by = {}
    for i, lab in enumerate(labels):
        if u is not None:
            by[lab] = 8 * np.pi ** 2 * num(u[i])
        else:
            by[lab] = num(b[i])
    out = np.array([by.get(getattr(s, "label", None), np.nan) for s in st])
    return None if np.isnan(out).all() else np.nan_to_num(out, nan=0.0)


def b_from_trajectory(positions: np.ndarray) -> np.ndarray:
    """B = 8π² ⟨u²⟩ per atom from unwrapped positions (frames, atoms, 3), the box's centre-of-mass drift removed;
    ⟨u²⟩ is the mean-square displacement along one axis about the atom's mean position."""
    x = np.asarray(positions, float)
    x = x - x.mean(axis=1, keepdims=True)
    u = x - x.mean(axis=0, keepdims=True)
    return 8 * np.pi ** 2 * (u ** 2).mean(axis=(0, 2))


def march_dollase(gvec: np.ndarray, normal: np.ndarray, r: float) -> np.ndarray:
    if r <= 0:
        raise ScatteringError(f"March–Dollase r {r}: must be > 0")
    n = normal / np.linalg.norm(normal)
    c = np.abs(gvec @ n) / np.linalg.norm(gvec, axis=1)
    c2 = np.clip(c ** 2, 0, 1)
    return (r ** 2 * c2 + (1 - c2) / r) ** -1.5


def _intensities(structure, refl: dict, wavelength: float, s: PowderSettings) -> np.ndarray:
    st = _structure(structure)
    frac = np.array([x.frac_coords for x in st], float)
    els = [x.specie.symbol for x in st]
    q = 2 * np.pi / refl["d"]
    w = sc.weights(sorted(set(els)), q, s.radiation, s.deuterate)
    fj = np.array([w[e] for e in els])
    B = site_b(st, s.b_iso)
    sq = (1 / (2 * refl["d"])) ** 2                                    # s² = (sin θ / λ)² = 1/(4 d²)
    fj = fj * np.exp(-B[:, None] * sq[None, :])                         # amplitude: exp(−B s²)
    F = (fj * np.exp(2j * np.pi * frac @ refl["hkl"].T)).sum(axis=0)
    th = np.radians(refl["two_theta"] / 2)
    lor = 1 / (np.sin(th) ** 2 * np.cos(th))
    pol = (1 + np.cos(2 * th) ** 2) if s.radiation == "xray" else 1.0
    inten = np.abs(F) ** 2 * lor * pol
    if s.preferred:
        hkl, r = s.preferred
        normal = np.asarray(hkl, float) @ st.lattice.reciprocal_lattice_crystallographic.matrix
        inten = inten * march_dollase(refl["gvec"], normal, float(r))
    return inten


def _merge(tt, inten, hkl, d, tol):
    order = np.argsort(tt)
    out = []
    for i in order:
        if out and abs(tt[i] - out[-1][0]) < tol:
            out[-1][1] += inten[i]
            out[-1][2].append(hkl[i])
        else:
            out.append([tt[i], inten[i], [hkl[i]], d[i]])
    return out


def _family_text(hkls) -> str:
    """The reflections of one peak, as their distinct |h| |k| |l| sets: "(1 1 0) ×4"."""
    fams = {}
    for h in hkls:
        key = tuple(sorted(np.abs(h), reverse=True))
        fams.setdefault(key, []).append(h)
    parts = []
    for _key, hs in fams.items():
        rep = max(hs, key=lambda h: tuple(h))
        parts.append("(" + " ".join(str(int(v)) for v in rep) + f") ×{len(hs)}")
    return ", ".join(parts)


def widths(two_theta, wavelength: float, s: PowderSettings) -> np.ndarray:
    """FWHM (° 2θ) at each peak: instrument (constant or Caglioti), size and strain in quadrature."""
    tt = np.asarray(two_theta, float)
    th = np.radians(tt / 2)
    if s.caglioti:
        U, V, W = s.caglioti
        w2 = U * np.tan(th) ** 2 + V * np.tan(th) + W
        if np.any(w2 <= 0):
            raise ScatteringError("Caglioti U, V, W give a width² ≤ 0 in this range")
    else:
        if s.fwhm <= 0 and not (s.size_nm or s.strain):
            raise ScatteringError("a peak shape needs fwhm > 0, Caglioti terms, a size or a strain")
        w2 = np.full_like(tt, max(s.fwhm, 0.0) ** 2)
    if s.size_nm:
        w2 = w2 + np.degrees(sc.SCHERRER_K * wavelength / (s.size_nm * 10 * np.cos(th))) ** 2
    if s.strain:
        w2 = w2 + np.degrees(4 * s.strain * np.tan(th)) ** 2
    return np.sqrt(w2)


def _pv(x, c, w, eta):
    sig = w / (2 * np.sqrt(2 * np.log(2)))
    g = np.exp(-0.5 * ((x - c) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
    lo = (w / 2) / (np.pi * ((x - c) ** 2 + (w / 2) ** 2))
    return eta * lo + (1 - eta) * g


def chebyshev_background(grid, coeffs, lo, hi) -> np.ndarray:
    if not len(coeffs):
        return np.zeros(len(grid))
    t = 2 * (np.asarray(grid, float) - lo) / (hi - lo) - 1
    return np.polynomial.chebyshev.chebval(t, coeffs)


def pattern(structure, s: PowderSettings | None = None) -> Pattern:
    """The powder pattern of a crystal with the settings' physics."""
    s = s or PowderSettings()
    lam, lam_text = sc.wavelength_of(s.wavelength)
    lo, hi = float(s.two_theta[0]), float(s.two_theta[1])
    if not 0 < lo < hi < 180:
        raise ScatteringError(f"2θ range {lo}–{hi}°: need 0 < from < to < 180")
    if not 0 <= s.eta <= 1:
        raise ScatteringError(f"η {s.eta}: between 0 (Gaussian) and 1 (Lorentzian)")
    refl = reflections(structure, lam, (lo, hi))
    inten = _intensities(structure, refl, lam, s)
    peaks = _merge(refl["two_theta"], inten, refl["hkl"], refl["d"], s.merge_tol)
    if peaks:
        # systematic absences (|F|² at round-off, e.g. NaCl's mixed-parity hkl) are not peaks
        top = max(pk[1] for pk in peaks)
        peaks = [pk for pk in peaks if pk[1] > 1e-9 * top]
    tt = np.array([p[0] for p in peaks]) + s.zero_shift
    ii = np.array([p[1] for p in peaks])
    dd = np.array([p[3] for p in peaks])
    fam = [_family_text(p[2]) for p in peaks]
    mult = [len(p[2]) for p in peaks]
    p = Pattern(lam, tt, ii, dd, fam)
    grid = np.arange(lo, hi + s.step / 2, s.step)
    prof = np.zeros(len(grid))
    w = widths(tt, lam, s) if len(tt) else np.zeros(0)
    for c, a, ww in zip(tt, ii, w, strict=True):
        prof += a * _pv(grid, c, ww, s.eta)
    lam2 = _ka2_of(s.wavelength) if s.ka2 else None
    if s.ka2 and lam2 is None:
        raise ScatteringError("the Kα2 doublet needs a named Kα1 wavelength (CuKa1, MoKa1, CoKa1, …)")
    if lam2:
        tt2 = 2 * np.degrees(np.arcsin(np.clip(lam2 / (2 * dd), 0, 1))) + s.zero_shift
        # same reflections at λ2: their LP factor differs slightly with θ, which is kept
        th1, th2 = np.radians((tt - s.zero_shift) / 2), np.radians((tt2 - s.zero_shift) / 2)

        def lp(th):
            pol = (1 + np.cos(2 * th) ** 2) if s.radiation == "xray" else 1.0
            return pol / (np.sin(th) ** 2 * np.cos(th))
        a2 = KA2_RATIO * ii * lp(th2) / lp(th1)
        w2 = widths(tt2, lam2, s)
        for c, a, ww in zip(tt2, a2, w2, strict=True):
            if lo <= c <= hi:
                prof += a * _pv(grid, c, ww, s.eta)
    prof += chebyshev_background(grid, s.background, lo, hi)
    p.grid, p.profile = grid, prof
    width = ("Caglioti U, V, W " + ", ".join(f"{v:g}" for v in s.caglioti) if s.caglioti
             else f"instrumental FWHM {s.fwhm:g}° 2θ")
    if s.size_nm:
        width += f"; crystallite {s.size_nm:g} nm (Scherrer, K {sc.SCHERRER_K:g})"
    if s.strain:
        width += f"; microstrain {s.strain:g} (4ε tan θ)"
    B = site_b(structure, s.b_iso)
    p.meta = {"method": "MolForge kinematic sum over every reflection (checked against pymatgen)",
              "radiation": ("X-ray, " + sc.XRAY_SOURCE) if s.radiation == "xray" else
              ("neutron, " + sc.NEUTRON_SOURCE + (", H as D" if s.deuterate else "")),
              "wavelength": lam_text + (f" + Kα2 {lam2} Å at {KA2_RATIO:g} × Kα1" if lam2 else ""),
              "peak shape": f"pseudo-Voigt, η {s.eta:g}; widths in quadrature: " + width,
              "Debye–Waller": (f"B {B.min():.3g}–{B.max():.3g} Å²" if B.any() else "not applied"),
              "preferred orientation": (f"March–Dollase along ({' '.join(map(str, s.preferred[0]))}), "
                                        f"r {s.preferred[1]:g}" if s.preferred else "none (random powder)"),
              "zero shift": f"{s.zero_shift:g}° 2θ", "multiplicity": mult,
              "intensity": "integrated, unscaled; the profile's peak areas equal them (Kα1)"}
    return p


def peak_table(p: Pattern, n: int | None = None) -> list[dict]:
    """Rows of 2θ, d, q, hkl, multiplicity and intensity relative to the strongest (100)."""
    if not len(p.intensity):
        return []
    rel = 100 * p.intensity / p.intensity.max()
    mult = p.meta.get("multiplicity") or [None] * len(rel)
    rows = [{"two_theta": float(t), "d": float(d), "q": float(q), "hkl": h, "multiplicity": m, "I_rel": float(r)}
            for t, d, q, h, m, r in zip(p.two_theta, p.d, p.q, p.hkl, mult, rel, strict=True)]
    if n:
        rows = sorted(rows, key=lambda r: -r["I_rel"])[:n]
        rows.sort(key=lambda r: r["two_theta"])
    return rows


# ---------------------------------------------------------------------------------------------------- measured
@dataclass
class Peak:
    centre: float
    fwhm: float
    area: float
    eta: float
    ok: bool = True
    note: str = ""


def fit_peaks(x, y, centres, window: float = 0.6, eta: float | None = None) -> list[Peak]:
    """A pseudo-Voigt plus a local straight line fitted around each centre (± ``window``° 2θ). ``eta`` fixed if
    given, else fitted in [0, 1]. A fit that fails or wanders more than half the window is marked not ok."""
    from scipy.optimize import curve_fit
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = []
    for c in centres:
        m = np.abs(x - c) <= window
        if m.sum() < 8:
            out.append(Peak(c, np.nan, np.nan, np.nan, False, "too few points"))
            continue
        xs, ys = x[m], y[m]
        base = np.linspace(ys[0], ys[-1], len(ys))
        a0 = max((ys - base).max(), 1e-12) * 0.2
        if eta is None:
            def f(t, c0, w, a, e, b0, b1):
                return a * _pv(t, c0, abs(w), np.clip(e, 0, 1)) + b0 + b1 * (t - c)
            p0 = [c, 0.15, a0, 0.5, ys.min(), 0.0]
        else:
            def f(t, c0, w, a, b0, b1):
                return a * _pv(t, c0, abs(w), eta) + b0 + b1 * (t - c)
            p0 = [c, 0.15, a0, ys.min(), 0.0]
        try:
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")      # OptimizeWarning on noise-free data (no covariance)
                popt, _ = curve_fit(f, xs, ys, p0=p0, maxfev=20000)
        except (RuntimeError, ValueError) as e:
            out.append(Peak(c, np.nan, np.nan, np.nan, False, str(e)[:80]))
            continue
        e_ = float(np.clip(popt[3], 0, 1)) if eta is None else float(eta)
        pk = Peak(float(popt[0]), float(abs(popt[1])), float(popt[2]), e_)
        if abs(pk.centre - c) > window / 2 or pk.area <= 0 or pk.fwhm > 2 * window:
            pk.ok, pk.note = False, "the fit left the peak"
        out.append(pk)
    return out


def williamson_hall(two_theta, fwhm, wavelength: float, instrumental=None, form: str = "linear") -> dict:
    """Size and microstrain from peak widths, β the sample width in radians after removing the instrumental
    width in quadrature (``instrumental``: a number or an array, ° 2θ).

    ``form`` linear (the usual plot, Lorentzian broadenings that add): β cos θ = K λ / L + 4 ε sin θ.
    ``form`` quadratic (Gaussian broadenings that add in quadrature, as MolForge's simulated widths do):
    (β cos θ)² = (K λ / L)² + (4 ε sin θ)²."""
    if form not in ("linear", "quadratic"):
        raise ScatteringError(f"Williamson–Hall form {form!r}: linear or quadratic")
    tt = np.asarray(two_theta, float)
    w = np.asarray(fwhm, float)
    ins = np.zeros_like(w) if instrumental is None else np.broadcast_to(np.asarray(instrumental, float), w.shape)
    b2 = w ** 2 - ins ** 2
    ok = b2 > 0
    if ok.sum() < 3:
        raise ScatteringError("Williamson–Hall needs at least 3 peaks broader than the instrument")
    th = np.radians(tt[ok] / 2)
    beta = np.radians(np.sqrt(b2[ok]))
    if form == "linear":
        X, Y = 4 * np.sin(th), beta * np.cos(th)
    else:
        X, Y = (4 * np.sin(th)) ** 2, (beta * np.cos(th)) ** 2
    A = np.vstack([np.ones_like(X), X]).T
    (c0, c1), *_ = np.linalg.lstsq(A, Y, rcond=None)
    pred = A @ np.array([c0, c1])
    ss = ((Y - Y.mean()) ** 2).sum()
    r2 = 1 - ((Y - pred) ** 2).sum() / ss if ss > 0 else float("nan")
    if form == "linear":
        size_term, eps = c0, c1
    else:
        size_term, eps = np.sqrt(c0) if c0 > 0 else 0.0, np.sqrt(c1) if c1 > 0 else 0.0
    size = sc.SCHERRER_K * wavelength / size_term / 10 if size_term > 0 else float("inf")
    return {"size_nm": float(size), "strain": float(eps), "r2": float(r2), "n": int(ok.sum()), "form": form,
            "x": X.tolist(), "y": Y.tolist(),
            "note": "intercept ≤ 0: size above what the widths resolve" if size_term <= 0 else ""}


def _crystal_system(st) -> str:
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    try:
        return SpacegroupAnalyzer(st, symprec=0.01).get_crystal_system()
    except Exception:
        return "triclinic"


def _lattice_from(params, system, base):
    from pymatgen.core import Lattice
    a, b, c, al, be, ga = base.abc + base.angles
    if system == "cubic":
        a = b = c = params[0]
    elif system in ("tetragonal", "hexagonal", "trigonal"):
        a = b = params[0]
        c = params[1]
    elif system == "orthorhombic":
        a, b, c = params[:3]
    elif system == "monoclinic":
        a, b, c = params[:3]
        # the unique angle is the one that isn't 90°
        angs = [al, be, ga]
        k = int(np.argmax(np.abs(np.array(angs) - 90)))
        angs[k] = params[3]
        al, be, ga = angs
    else:
        a, b, c, al, be, ga = params[:6]
    return Lattice.from_parameters(a, b, c, al, be, ga)


def _free(system, lat) -> list[float]:
    a, b, c = lat.abc
    al, be, ga = lat.angles
    return {"cubic": [a], "tetragonal": [a, c], "hexagonal": [a, c], "trigonal": [a, c],
            "orthorhombic": [a, b, c],
            "monoclinic": [a, b, c, [al, be, ga][int(np.argmax(np.abs(np.array([al, be, ga]) - 90)))]]
            }.get(system, [a, b, c, al, be, ga])


def refine_cell(structure, x, y, settings: PowderSettings | None = None, n_peaks: int = 12,
                window: float = 0.5, min_rel: float = 2.0) -> dict:
    """Lattice parameters fitted to the positions of the measured peaks nearest the model's strongest ones (hkl
    from the model; the crystal system's constraints kept; a zero shift fitted too). Peaks closer than 2 widths
    to another model peak are left out (overlaps)."""
    from scipy.optimize import least_squares
    s = settings or PowderSettings()
    st = _structure(structure)
    lam, _ = sc.wavelength_of(s.wavelength)
    p = pattern(st, PowderSettings(**{**s.__dict__, "ka2": False, "zero_shift": 0.0, "background": ()}))
    rel = 100 * p.intensity / p.intensity.max()
    w = widths(p.two_theta, lam, s)
    iso = np.ones(len(p.two_theta), bool)
    for i in range(len(p.two_theta)):
        near = np.abs(p.two_theta - p.two_theta[i]) < 2 * w[i]
        near[i] = False
        if near.any() and rel[near].max() > 0.3 * rel[i]:
            iso[i] = False
    cand = np.flatnonzero(iso & (rel >= min_rel) & (p.two_theta > float(np.min(x))) & (p.two_theta < float(np.max(x))))
    cand = cand[np.argsort(-rel[cand])][:n_peaks]
    if len(cand) < 3:
        raise ScatteringError("fewer than 3 well-separated model peaks in the measured range")
    fits = fit_peaks(x, y, p.two_theta[cand], window=window)
    use = [(i, f) for i, f in zip(cand, fits, strict=True) if f.ok]
    if len(use) < 3:
        raise ScatteringError("fewer than 3 measured peaks could be fitted")
    # hkl of each used peak: its first reflection
    refl = reflections(st, lam, s.two_theta)
    hkl_of = []
    for i, _f in use:
        k = int(np.argmin(np.abs(refl["two_theta"] - p.two_theta[i])))
        hkl_of.append(refl["hkl"][k])
    hkl_of = np.array(hkl_of)
    obs = np.array([f.centre for _, f in use])
    system = _crystal_system(st)
    x0 = _free(system, st.lattice) + [0.0]

    def calc(params):
        lat = _lattice_from(params[:-1], system, st.lattice)
        g = np.linalg.norm(hkl_of @ lat.reciprocal_lattice_crystallographic.matrix, axis=1)
        return 2 * np.degrees(np.arcsin(np.clip(g * lam / 2, 0, 1))) + params[-1]
    res = least_squares(lambda q: calc(q) - obs, x0)
    lat = _lattice_from(res.x[:-1], system, st.lattice)
    resid = calc(res.x) - obs
    dof = max(len(obs) - len(x0), 1)
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * (resid ** 2).sum() / dof
        se = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        se = np.full(len(x0), np.nan)
    a0 = st.lattice.abc + st.lattice.angles
    a1 = lat.abc + lat.angles
    return {"crystal_system": system, "model": {k: float(v) for k, v in zip("a b c alpha beta gamma".split(), a0, strict=True)},
            "refined": {k: float(v) for k, v in zip("a b c alpha beta gamma".split(), a1, strict=True)},
            "change_pct": {k: float(100 * (v1 - v0) / v0) for k, v0, v1 in zip("a b c alpha beta gamma".split(), a0, a1, strict=True)},
            "volume_change_pct": float(100 * (lat.volume - st.lattice.volume) / st.lattice.volume),
            "zero_shift": float(res.x[-1]), "se": [float(v) for v in se], "rms_deg": float(np.sqrt(np.mean(resid ** 2))),
            "peaks": [{"hkl": "(" + " ".join(str(int(v)) for v in h) + ")", "obs": float(o), "calc": float(o + r),
                       "model": float(p.two_theta[i])} for (i, _), h, o, r in zip(use, hkl_of, obs, resid, strict=True)],
            "lattice": lat, "note": "positions only (a Pawley-type fit), not Rietveld"}


# ---------------------------------------------------------------------------------------------------- amorphous
def lab_curve(q, s_q, conc: dict, two_theta, wavelength: float, radiation: str = "xray",
              deuterate: bool = False, polarisation: bool = True) -> np.ndarray:
    """An MD box's S(q) as the intensity a diffractometer records against 2θ, per atom:
    I = ⟨w²⟩ + ⟨w⟩² (S − 1), times the polarisation factor (1 + cos² 2θ)/2 for X-rays. No Lorentz factor (an
    amorphous sample isn't a sum of Bragg peaks), absorption or Compton scattering."""
    tt = np.asarray(two_theta, float)
    qq = sc.q_from_two_theta(tt, wavelength)
    S = np.interp(qq, np.asarray(q, float), np.asarray(s_q, float), left=np.nan, right=1.0)
    w = sc.weights(list(conc), qq, radiation, deuterate)
    wm = sum(conc[e] * w[e] for e in conc)
    w2 = sum(conc[e] * w[e] ** 2 for e in conc)
    out = w2 + wm ** 2 * (S - 1)
    if radiation == "xray" and polarisation:
        out = out * (1 + np.cos(np.radians(tt)) ** 2) / 2
    return out


def crystallinity(x, y, crystal, amorphous, background_degree: int = 1) -> dict:
    """y ≈ a·crystal + b·amorphous + polynomial background, a, b ≥ 0 (non-negative least squares); the
    crystallinity is a∫crystal / (a∫crystal + b∫amorphous) over the range. ``crystal`` and ``amorphous`` are on
    the grid ``x``."""
    from scipy.optimize import nnls
    x, y = np.asarray(x, float), np.asarray(y, float)
    c, a = np.asarray(crystal, float), np.asarray(amorphous, float)
    ok = np.isfinite(c) & np.isfinite(a) & np.isfinite(y)
    t = 2 * (x - x[ok].min()) / (x[ok].max() - x[ok].min()) - 1
    cols = [c, a]
    # background: Chebyshev terms, each split into ± parts so NNLS can give either sign
    for k in range(background_degree + 1):
        ck = np.polynomial.chebyshev.chebval(t, [0] * k + [1])
        cols += [ck, -ck]
    A = np.vstack(cols).T[ok]
    coef, _ = nnls(A, y[ok])
    ca, cb = coef[0], coef[1]
    bg = A[:, 2:] @ coef[2:]
    fit = A @ coef
    wgt = np.gradient(x[ok])
    ic, ia = (ca * c[ok] * wgt).sum(), (cb * a[ok] * wgt).sum()
    rwp = float(np.sqrt(((y[ok] - fit) ** 2).sum() / max((y[ok] ** 2).sum(), 1e-300)))
    return {"crystallinity": float(ic / (ic + ia)) if ic + ia > 0 else float("nan"), "scale_crystal": float(ca),
            "scale_amorphous": float(cb), "rwp": rwp, "fit": fit, "background": bg, "mask": ok,
            "note": "areas over the fitted range; no Compton or absorption correction"}


def segal_index(x, y, peak=(21.0, 24.0), amorphous_at: float = 18.0) -> dict:
    """Cellulose crystallinity index (Segal et al. 1959): CrI = (I_200 − I_am) / I_200, I_200 the maximum within
    ``peak`` (° 2θ, Cu Kα: the (200) peak near 22.7°), I_am the intensity at ``amorphous_at`` (≈ 18°). Heights,
    not areas: an empirical index, not a crystalline fraction. A perfect crystal does not give 1: the minimum near
    18° is where broad peaks overlap (French, Cellulose 21, 885, 2014). MolForge's pattern of the Nishiyama 2002
    Iβ crystal with 1.5° FWHM gives 0.94 (checked 2026-12-25)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = (x >= peak[0]) & (x <= peak[1])
    if not m.any():
        raise ScatteringError(f"no data in {peak[0]}–{peak[1]}° 2θ")
    i200 = float(y[m].max())
    iam = float(np.interp(amorphous_at, x, y))
    return {"CrI": (i200 - iam) / i200, "I_200": i200, "I_am": iam,
            "two_theta_200": float(x[m][np.argmax(y[m])]), "amorphous_at": amorphous_at}


@dataclass
class Overlay:
    """Two patterns on one grid, scaled, with their difference (A3)."""
    grid: np.ndarray
    a: np.ndarray
    b: np.ndarray
    diff: np.ndarray = field(default_factory=lambda: np.zeros(0))


def overlay(pa: Pattern, pb: Pattern) -> Overlay:
    lo = max(pa.grid[0], pb.grid[0])
    hi = min(pa.grid[-1], pb.grid[-1])
    g = pa.grid[(pa.grid >= lo) & (pa.grid <= hi)]
    a = np.interp(g, pa.grid, pa.profile)
    b = np.interp(g, pb.grid, pb.profile)
    a = a / a.max() * 100 if a.max() > 0 else a
    b = b / b.max() * 100 if b.max() > 0 else b
    return Overlay(g, a, b, b - a)


def shifts(pa: Pattern, pb: Pattern, n: int = 10) -> list[dict]:
    """The strongest peaks of ``pa`` matched by hkl text in ``pb``: Δ2θ and Δd."""
    rows = []
    idx = np.argsort(-pa.intensity)[:n]
    for i in sorted(idx, key=lambda k: pa.two_theta[k]):
        if pa.hkl[i] in pb.hkl:
            j = pb.hkl.index(pa.hkl[i])
            rows.append({"hkl": pa.hkl[i], "two_theta_a": float(pa.two_theta[i]), "two_theta_b": float(pb.two_theta[j]),
                         "shift": float(pb.two_theta[j] - pa.two_theta[i]), "d_a": float(pa.d[i]), "d_b": float(pb.d[j])})
    return rows
