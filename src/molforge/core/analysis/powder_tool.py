"""The Powder Pattern tool's work (ADR-0055 A), shared by Analyze › Powder Pattern… and ``molforge xrd``: a dict
of settings in, patterns, the peak table, shifts against a second crystal and the comparison with a measured file
out; cell refinement and Williamson–Hall on the measured file; CSV writers."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


def _b_values(text: str) -> dict | None:
    """'C=1.5, O=2' → {"C": 1.5, "O": 2.0}; empty → None."""
    text = (text or "").strip()
    if not text:
        return None
    out = {}
    for part in text.replace(";", ",").split(","):
        if not part.strip():
            continue
        if "=" not in part:
            raise ValueError(f"B factors: write element=value, e.g. C=1.5 (got {part.strip()!r})")
        k, v = part.split("=", 1)
        out[k.strip()] = float(v)
    return out


def settings_from(v: dict):
    from molforge.core.analysis.powder import PowderSettings
    wl = v.get("custom_wavelength") if v.get("wavelength") == "custom" else v.get("wavelength", "CuKa1")
    pref = None
    if v.get("preferred_hkl"):
        hkl = tuple(int(x) for x in str(v["preferred_hkl"]).replace(",", " ").split())
        if len(hkl) != 3:
            raise ValueError("preferred orientation: give three integers, e.g. 0 0 1")
        pref = (hkl, float(v.get("preferred_r", 1.0)))
    cag = None
    if v.get("caglioti"):
        cag = tuple(float(x) for x in v["caglioti"])
    b = v.get("b_iso")
    if isinstance(b, str):
        b = _b_values(b)
    return PowderSettings(wavelength=wl, ka2=bool(v.get("ka2")), two_theta=(float(v.get("from", 5.0)),
                                                                             float(v.get("to", 60.0))),
                          step=float(v.get("step", 0.02)), radiation=v.get("radiation", "xray"),
                          deuterate=bool(v.get("deuterate")), eta=float(v.get("eta", 0.5)),
                          fwhm=float(v.get("fwhm", 0.1)), caglioti=cag, size_nm=float(v.get("size_nm", 0.0)),
                          strain=float(v.get("strain", 0.0)), zero_shift=float(v.get("zero_shift", 0.0)),
                          b_iso=b, preferred=pref)


def compute(v: dict) -> dict:
    """The window's work. ``v``: ``crystal`` (path), optional ``compare`` (path), ``measured`` (path),
    ``b_from_cif`` (bool), and the settings of :func:`settings_from`. Returns the patterns, the peak table, the
    shifts against the second crystal, and the comparison with the measured file."""
    from molforge.core.analysis import powder as pw
    from molforge.core.analysis import scattering as sc
    from molforge.core.build.crystal import read_crystal
    if not v.get("crystal"):
        raise ValueError("open a crystal file first")
    s = settings_from(v)
    out: dict = {"notes": []}
    cr = read_crystal(v["crystal"])
    if v.get("b_from_cif") and str(v["crystal"]).lower().endswith(".cif"):
        b = pw.b_from_cif(v["crystal"])
        if b is None:
            out["notes"].append("the CIF has no U_iso or B_iso: no Debye–Waller factors")
        else:
            st = cr.pymatgen()
            if len(b) == len(st):
                s.b_iso = b
            else:
                out["notes"].append("the CIF's sites and the crystal's atoms differ in number: B factors not used")
    p = pw.pattern(cr, s)
    out["pattern"], out["name"] = p, cr.name
    out["peaks"] = pw.peak_table(p)
    if v.get("compare"):
        c2 = read_crystal(v["compare"])
        p2 = pw.pattern(c2, s)
        out["pattern2"], out["name2"] = p2, c2.name
        out["shifts"] = pw.shifts(p, p2)
    if v.get("measured"):
        xo, yo = sc.read_measured(v["measured"])
        out["measured"] = (xo, yo)
        out["compare"] = sc.compare(xo, yo, p.grid, p.profile)
    return out


def refine(v: dict) -> dict:
    from molforge.core.analysis import powder as pw
    from molforge.core.analysis import scattering as sc
    from molforge.core.build.crystal import read_crystal
    if not v.get("measured"):
        raise ValueError("load a measured pattern first")
    xo, yo = sc.read_measured(v["measured"])
    return pw.refine_cell(read_crystal(v["crystal"]), xo, yo, settings_from(v))


def size_strain(v: dict) -> dict:
    """Williamson–Hall on the measured peaks nearest the model's strongest ones, the instrumental width
    (constant FWHM or Caglioti) removed."""
    from molforge.core.analysis import powder as pw
    from molforge.core.analysis import scattering as sc
    from molforge.core.build.crystal import read_crystal
    if not v.get("measured"):
        raise ValueError("load a measured pattern first")
    xo, yo = sc.read_measured(v["measured"])
    s = settings_from(v)
    p = pw.pattern(read_crystal(v["crystal"]), pw.PowderSettings(**{**s.__dict__, "size_nm": 0.0, "strain": 0.0}))
    strong = p.two_theta[(100 * p.intensity / p.intensity.max() > 3) & (p.two_theta > xo.min()) &
                         (p.two_theta < xo.max())]
    fits = [f for f in pw.fit_peaks(xo, yo, strong) if f.ok]
    tt = np.array([f.centre for f in fits])
    lam, _ = sc.wavelength_of(s.wavelength)
    ins = pw.widths(tt, lam, pw.PowderSettings(**{**s.__dict__, "size_nm": 0.0, "strain": 0.0}))
    r = pw.williamson_hall(tt, [f.fwhm for f in fits], lam, instrumental=ins)
    r["peaks"] = [{"two_theta": f.centre, "fwhm": f.fwhm} for f in fits]
    return r


def write_curves(path: Path, r: dict) -> None:
    p = r["pattern"]
    cols = {"two_theta": p.grid, r["name"]: p.profile}
    if "pattern2" in r:
        cols[r["name2"]] = np.interp(p.grid, r["pattern2"].grid, r["pattern2"].profile)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for i in range(len(p.grid)):
            w.writerow([f"{cols[k][i]:.6g}" for k in cols])


def write_peaks(path: Path, peaks: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["two_theta", "d", "q", "hkl", "multiplicity", "I_rel"])
        for r in peaks:
            w.writerow([f"{r['two_theta']:.4f}", f"{r['d']:.5f}", f"{r['q']:.5f}", r["hkl"], r["multiplicity"],
                        f"{r['I_rel']:.3f}"])
