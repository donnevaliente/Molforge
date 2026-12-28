"""The Scattering modifier (ADR-0038): S(q) and G(r) from frames, X-ray or neutron weighted, or a crystal's powder
pattern from the first frame of the range; a measured pattern can be laid beside either."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ... import scattering as sc
from ..frame import Table
from ..pipeline import register
from .trajectory import _Ranged


@register
@dataclass
class Scattering(_Ranged):
    """Simulated scattering (ADR-0038).

    ``mode`` **S(q)**: the total structure factor of the box, Faber–Ziman normalised, from element-pair partials
    weighted by X-ray form factors f(q) or neutron coherent lengths (``radiation``; ``deuterate`` H for neutrons),
    by the exact sum on the box's reciprocal lattice (``route`` direct: up to ``k_per_shell`` k-vectors in each of
    ``bins`` shells to ``q_max``) or by Fourier transform of the partial g(r) (``route`` rdf, Lorch window, r to
    half the box). The mean over frames, its SE from block averages, each pair's share of S(q) − 1, and G(r) from
    S(q). q below the box's 2π/L is not reported.

    ``mode`` **powder**: the X-ray powder pattern of the first frame of the range as a crystal (pymatgen, kinematic,
    Lorentz-polarisation; no Debye–Waller), at ``wavelength`` (CuKa1, CuKa, MoKa, CoKa or Å) over ``two_theta_from``
    –``two_theta_to``, with pseudo-Voigt peaks of ``fwhm`` (° 2θ) or of a Scherrer crystallite ``size_nm``.

    ``measured``: a two-column file (2θ for powder; q, or 2θ with ``measured_x`` two_theta, for S(q)) overlaid after
    least-squares scaling, with R_wp (not a Rietveld fit).

    S(q) mode also gives the **lab curve** (ADR-0055 C1): the box's intensity against 2θ at ``wavelength`` over
    ``two_theta_from``–``two_theta_to``, ⟨w²⟩ + ⟨w⟩²(S − 1) with the X-ray polarisation factor, to lay over a
    measured diffractogram of an amorphous sample."""
    cites = ("pymatgen",)
    mode: str = "S(q)"
    radiation: str = "xray"
    deuterate: bool = False
    route: str = "direct"
    q_max: float = 20.0
    bins: int = 200
    k_per_shell: int = 500
    wavelength: str = "CuKa1"
    two_theta_from: float = 5.0
    two_theta_to: float = 60.0
    fwhm: float = 0.1
    size_nm: float = 0.0
    measured: str = ""
    measured_x: str = "q"           # S(q) mode: the measured file's x, q (against S) or two_theta (against the lab curve)

    title = "Scattering: S(q), G(r), powder pattern"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        if self.mode == "powder":
            return self._powder(pipeline, index)
        if self.mode != "S(q)":
            raise ValueError(f"mode {self.mode!r}: S(q) or powder")
        if self.route not in ("direct", "rdf"):
            raise ValueError(f"route {self.route!r}: direct or rdf")
        rows, shares_sum, kset, conc, qmin, q = [], {}, None, None, None, None
        nf = 0
        for _k, fr in self.frames(pipeline, index, progress, cancel):
            el = sc._elements(fr)
            if conc is None:
                conc = {e: float((el == e).mean()) for e in sorted(set(el))}
            if fr.cell is None:
                raise ValueError("this frame has no cell")
            qm = sc.q_min_of(fr)
            qmin = qm if qmin is None else max(qmin, qm)
            if self.route == "direct":
                if kset is None:
                    kset = sc.k_vectors(fr.cell.matrix, float(self.q_max), int(self.bins), int(self.k_per_shell))
                q, parts = sc.partials_direct(fr, float(self.q_max), int(self.bins), kset=kset)
                res = sc.combine(q, parts, conc, self.radiation, self.deuterate)
            else:
                half = 0.5 * min(np.asarray(fr.cell.lengths, float)) * 0.999
                r, g, rho = sc.partial_rdfs(fr, half, max(100, int(half / 0.05)))
                q = (np.arange(int(self.bins)) + 0.5) * float(self.q_max) / int(self.bins)
                res = sc.sq_from_rdf(r, g, rho, conc, q, self.radiation, self.deuterate)
            rows.append(res["S"])
            for name, v in res["shares"].items():
                shares_sum[name] = shares_sum.get(name, 0.0) + v
            nf += 1
        rows = np.array(rows)
        ok = q >= qmin * 0.999
        s_mean = np.full(rows.shape[1], np.nan)
        s_mean[ok] = np.nanmean(rows[:, ok], axis=0)        # shells below 2π/L hold no k-vectors: left out
        se = sc.block_se(rows)
        cols = {"q": q[ok], "S": s_mean[ok], "S_se": se[ok]}
        for name, v in shares_sum.items():
            cols[f"share_{name}"] = (v / nf)[ok]
        meta = {"definition": "Faber–Ziman total S(q) = 1 + [I(q)/N − ⟨w²⟩]/⟨w⟩²; share_a-b: that pair's weighted part "
                              "of S(q) − 1 (they add up to it)",
                "radiation": self.radiation + (" (H as D)" if (self.radiation == "neutron" and self.deuterate) else ""),
                "weights": sc.XRAY_SOURCE if self.radiation == "xray" else sc.NEUTRON_SOURCE,
                "route": (f"direct sum on the box's reciprocal lattice, up to {self.k_per_shell} k-vectors a shell"
                          if self.route == "direct" else "Fourier transform of the partial g(r) to half the box, "
                          "Lorch window"),
                "q range": f"{qmin:.4g} (2π/L of the box) to {self.q_max:g} Å⁻¹ in {self.bins} shells",
                "SE": "block averages of the per-frame S(q)" if nf >= 4 else "not available (fewer than 4 frames)",
                "frames": self.range_text(pipeline), "composition": ", ".join(f"{e} {c:.4f}" for e, c in conc.items())}
        out = {"sq": Table("sq", cols, {"q": "Å⁻¹"}, meta)}
        qv, sv = cols["q"], cols["S"]
        fin = np.isfinite(sv)
        r = np.linspace(0.5, 20.0, 391)
        out["gr"] = Table("gr", {"r": r, "G": sc.pdf_from_sq(qv[fin], sv[fin], r)}, {"r": "Å", "G": "Å⁻²"},
                          {"definition": "reduced PDF G(r) = (2/π) ∫ q [S(q) − 1] sin(qr) dq over the q of the sq "
                                         "table (truncation at q_max broadens it)"})
        # the lab curve (ADR-0055 C1): what a diffractometer records from this amorphous box against 2θ
        from ... import powder as pw
        lam, lam_text = sc.wavelength_of(self.wavelength)
        tt_max = min(float(self.two_theta_to), float(np.nan_to_num(sc.two_theta_from_q(np.array([qv[fin].max()]),
                                                                                       lam)[0], nan=179.0)))
        tt_min = max(float(self.two_theta_from), float(sc.two_theta_from_q(np.array([qv[fin].min()]), lam)[0]))
        if tt_max > tt_min:
            tt = np.arange(tt_min, tt_max, 0.05)
            lab = pw.lab_curve(qv[fin], sv[fin], conc, tt, lam, self.radiation, self.deuterate)
            out["lab"] = Table("lab", {"two_theta": tt, "intensity": lab, "relative": 100 * lab / np.nanmax(lab)},
                               {"two_theta": "°"},
                               {"definition": "I(2θ) per atom = ⟨w²⟩ + ⟨w⟩² (S − 1)" + (", × (1 + cos² 2θ)/2"
                                              if self.radiation == "xray" else ""),
                                "wavelength": lam_text, "range": f"2θ {tt_min:.2f}–{tt_max:.2f}° (the q of the sq "
                                "table; below 2π/L the box says nothing)",
                                "not included": "Lorentz factor (no Bragg peaks), absorption, Compton scattering, "
                                                "instrument background"})
        if self.measured:
            if self.measured_x == "two_theta" and "lab" in out:
                lt = out["lab"].columns
                out["measured"] = self._measured(lt["two_theta"], lt["intensity"], "two_theta")
            else:
                out["measured"] = self._measured(qv[fin], sv[fin], "q")
        return out

    def _powder(self, pipeline, index) -> dict[str, Table]:
        from pymatgen.core import Lattice, Structure
        idx = self.indices(pipeline)
        fr = pipeline.frame(idx[0], upto=index)
        if fr.cell is None:
            raise ValueError("a powder pattern needs the crystal's cell")
        el = sc._elements(fr)
        m = np.asarray(fr.cell.matrix, float)
        frac = (np.asarray(fr.positions, float) - np.asarray(fr.cell.origin, float)) @ np.linalg.inv(m)
        st = Structure(Lattice(m), list(el), frac % 1.0)
        size = float(self.size_nm) or None
        p = sc.powder_pattern(st, self.wavelength, (self.two_theta_from, self.two_theta_to),
                              fwhm=None if size else float(self.fwhm), size_nm=size)
        peaks = Table("peaks", {"two_theta": p.two_theta, "q": p.q, "d": p.d, "intensity": p.intensity,
                                "relative": 100 * p.intensity / p.intensity.max(), "hkl": np.array(p.hkl)},
                      {"two_theta": "°", "q": "Å⁻¹", "d": "Å"}, {**p.meta, "frame": f"frame {idx[0]}"})
        out = {"peaks": peaks}
        if len(p.grid):
            out["pattern"] = Table("pattern", {"two_theta": p.grid, "intensity": p.profile,
                                               "relative": 100 * p.profile / p.profile.max()},
                                   {"two_theta": "°"}, p.meta)
            if self.measured:
                out["measured"] = self._measured(p.grid, p.profile, "two_theta")
        return out

    def _measured(self, x, y, xname) -> Table:
        xo, yo = sc.read_measured(self.measured)
        c = sc.compare(xo, yo, x, y)
        return Table("measured", {xname: c["x"], "measured": c["measured"], "simulated_scaled": c["simulated_scaled"]},
                     {}, {"file": self.measured, "R_wp": f"{c['R_wp']:.4f}", "scale": f"{c['scale']:.6g}",
                          "shared range": f"{c['range'][0]:.4g}–{c['range'][1]:.4g}", "points": c["points"],
                          "note": c["note"]})

    def figures(self, tables, stem):
        from .. import export
        paths = []
        if "sq" in tables:
            paths += export.plot_table(tables["sq"], stem.with_name(f"{stem.name}_sq"), "q", ["S"],
                                       xlabel="q (Å⁻¹)", ylabel="S(q)")
            paths += export.plot_table(tables["gr"], stem.with_name(f"{stem.name}_gr"), "r", ["G"],
                                       xlabel="r (Å)", ylabel="G(r) (Å⁻²)")
        if "lab" in tables:
            paths += export.plot_table(tables["lab"], stem.with_name(f"{stem.name}_lab"), "two_theta", ["relative"],
                                       xlabel="2θ (°)", ylabel="Relative intensity")
        if "pattern" in tables:
            marks = None
            if "peaks" in tables:
                pk, pt = tables["peaks"].columns, tables["pattern"].columns
                marks = sc.pattern_marks(pk["two_theta"], pk["intensity"], pk["hkl"], pt["two_theta"],
                                         pt["relative"])
            paths += export.plot_table(tables["pattern"], stem.with_name(f"{stem.name}_xrd"), "two_theta",
                                       ["relative"], xlabel="2θ (°)", ylabel="Relative intensity", marks=marks)
        if "measured" in tables:
            t = tables["measured"]
            x = next(iter(t.columns))
            paths += export.plot_table(t, stem.with_name(f"{stem.name}_measured"), x,
                                       ["measured", "simulated_scaled"],
                                       xlabel="2θ (°)" if x == "two_theta" else "q (Å⁻¹)")
        return paths
