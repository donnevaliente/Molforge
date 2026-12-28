"""Small-angle scattering from coarse-grained boxes (ADR-0055 C5).

A CG box of tens of nanometres reaches q of 0.01–0.05 Å⁻¹, below anything an atomistic box resolves, which is where
blend domains, network heterogeneity and density fluctuations show. Each bead scatters with one weight:

* X-rays: the electrons of the atoms it stands for (Σ Z);
* neutrons: the sum of their coherent scattering lengths (Σ b), with the hydrogens of chosen bead types replaced by
  deuterium, the contrast route of SANS on blends.

A bead is treated as a point. That holds while q·R_bead ≪ 1: with beads of about 2–3 Å radius, up to about
q = 0.3 Å⁻¹, which :func:`saxs` uses as its default upper limit and states. Above it the bead's own form factor
(which this leaves out) matters. The lowest q is 2π/L of the box, the same caution as ADR-0038.

S(q) is the Faber–Ziman total, with the bead types as the "elements", computed by the exact sum on the box's
reciprocal lattice (:func:`molforge.core.analysis.scattering.partials_direct`). I(q) per bead, in units of the
weight squared (electrons² or fm²), is ⟨w⟩² (S(q) − 1) + ⟨w²⟩, so a blend's contrast shows directly.

The absolute intensity, I(q)/V = |Σᵢ wᵢ exp(i k·rᵢ)|² / V (in cm⁻¹ with r_e² for X-rays, fm² for neutrons), doesn't
depend on how atoms are grouped while q·R_bead ≪ 1: a bead's amplitude is then its atoms' summed amplitude. So the
same quantity from the atomistic run (:func:`atomistic`) checks the CG model's density fluctuations directly: as
q → 0, I(q)/V → ⟨w⟩²_V ρ kT κ_T, so a CG model with the wrong compressibility shows here even when its RDFs match.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ..analysis.scattering import NEUTRON_B_FM, ScatteringError, block_se, k_vectors, partials_direct

POINT_Q_MAX = 0.3       # Å⁻¹: beads as points (q·R ≲ 1 for R ≈ 3 Å)
R_E_CM = 2.8179403e-13  # classical electron radius, cm (CODATA)
TO_CM = {"xray": R_E_CM ** 2 * 1e24, "neutron": 1e-26 * 1e24}   # (weight² / Å³) → cm⁻¹

Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17, "B": 5, "Br": 35}


def bead_weights(beads, element_symbols, radiation: str = "xray", deuterate=()) -> dict[str, float]:
    """Each bead type's scattering weight: the mean over its beads of Σ Z (xray) or Σ b in fm (neutron) of the
    atoms it stands for. ``deuterate``: bead types whose hydrogens are taken as deuterium (neutrons only).
    ``element_symbols``: the element of each atom row."""
    deuterate = set(deuterate or ())
    unknown = deuterate - set(beads.types)
    if unknown:
        raise ScatteringError(f"no bead type {', '.join(sorted(unknown))} to deuterate "
                              f"(types: {', '.join(beads.type_names())})")
    if deuterate and radiation != "neutron":
        raise ScatteringError("deuteration changes neutron contrast only; use radiation neutron")
    per: dict[str, list[float]] = {}
    for t, rows in zip(beads.types, beads.atoms):
        w = 0.0
        for e in np.asarray(element_symbols)[rows]:
            if radiation == "xray":
                if e not in Z:
                    raise ScatteringError(f"no electron count for {e!r}")
                w += Z[e]
            elif radiation == "neutron":
                key = "D" if (e == "H" and t in deuterate) else e
                if key not in NEUTRON_B_FM:
                    raise ScatteringError(f"no neutron scattering length for {key!r}")
                w += NEUTRON_B_FM[key]
            else:
                raise ScatteringError(f"radiation {radiation!r}: xray or neutron")
        per.setdefault(t, []).append(w)
    return {t: float(np.mean(v)) for t, v in per.items()}


def intensity(positions, L, w_points, q_max: float, bins: int, kset=None, per_bin: int = 400) -> np.ndarray:
    """|Σ wᵢ exp(i k·rᵢ)|² / V of one orthorhombic frame, averaged over the k of each of ``bins`` shells up to
    ``q_max`` (NaN where a shell has no k). ``w_points``: each point's weight."""
    L = np.asarray(L, float)
    k, shell = kset if kset is not None else k_vectors(np.diag(L), q_max, bins, per_bin)
    nvec = np.rint(k * L / (2 * np.pi))
    frac = np.asarray(positions, float) / L
    frac -= np.floor(frac)
    tn = (2 * np.pi * nvec.T).astype(np.float32)
    w = np.asarray(w_points, float)
    re = np.zeros(len(k))
    im = np.zeros(len(k))
    step = max(1, 8_000_000 // max(1, len(k)))
    for i in range(0, len(frac), step):
        ph = frac[i:i + step].astype(np.float32) @ tn
        re += (w[i:i + step, None] * np.cos(ph)).sum(axis=0)
        im += (w[i:i + step, None] * np.sin(ph)).sum(axis=0)
    count = np.bincount(shell, minlength=bins).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.bincount(shell, weights=re ** 2 + im ** 2, minlength=bins) / count / np.prod(L)


def atomistic(data: Path, dump: Path, radiation: str = "xray", deuterate_elements: bool = False,
              q_max: float = POINT_Q_MAX, bins: int = 60, frames: str = ":") -> dict:
    """I(q)/V of the atomistic run, every atom weighted by Z (xray, the forward-scattering limit the CG beads
    use) or b (neutron). Each frame uses its own box's k (an NPT run is fine); the shells are the same."""
    from ..analysis.pipeline.sources import DumpSource
    src = DumpSource(str(dump), data=str(data))
    n = len(src)
    a, b, c = (frames.split(":") + ["", ""])[:3]
    idx = range(int(a) if a else 0, int(b) if b else n, int(c) if c else 1)
    rows, nws = [], []
    for i in idx:
        fr = src.frame(i)
        el = np.asarray(fr.particles.get("element")).astype(str)
        if radiation == "xray":
            w = np.array([Z[e] for e in el], float)
        else:
            w = np.array([NEUTRON_B_FM["D" if (e == "H" and deuterate_elements) else e] for e in el])
        m = np.asarray(fr.cell.matrix, float)
        if np.abs(m - np.diag(np.diag(m))).max() > 1e-6:
            raise ScatteringError("a triclinic box: not handled here")
        L = np.diag(m)
        nws.append(w.sum() / np.prod(L))
        rows.append(intensity(np.asarray(fr.positions) - np.asarray(fr.cell.origin), L, w, q_max, bins))
    rows = np.array(rows)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(rows, axis=0)
    se = _nan_block_se(rows)
    q = (np.arange(bins) + 0.5) * q_max / bins
    keep = ~np.isnan(mean)
    return {"q": q[keep], "I_cm": mean[keep] * TO_CM[radiation], "I_cm_se": se[keep] * TO_CM[radiation],
            "frames": len(rows), "radiation": radiation, "weight_density_A3": float(np.mean(nws))}


def mapped_frames(folder: Path, frames: str | None = None):
    """(bead positions, box lengths) of the atomistic run behind a CG folder, mapped as cg-target maps it, for
    ``frames`` start:stop:every (default: the frames cg-target used). Also returns the beads."""
    from ..analysis.pipeline.sources import DumpSource
    from .mapping import Mapping, bead_positions
    from .workflow import _load, _topology
    folder = Path(folder)
    rec, beads, _bm, _t, _x, _L = _load(folder)
    centre = Mapping.from_json(rec["mapping"]).centre
    t = _topology(Path(rec["data"]))
    masses = t.masses[t.type - 1]
    srcs = [DumpSource(str(d), data=str(rec["data"])) for d in rec["dump"]]
    a, b, c = (str(frames or rec.get("frames") or ":").split(":") + ["", ""])[:3]

    def gen():
        for src in srcs:
            for i in range(int(a) if a else 0, min(int(b) if b else len(src), len(src)), int(c) if c else 1):
                fr = src.frame(i)
                L = np.diag(np.asarray(fr.cell.matrix, float)).copy()
                yield bead_positions(beads, fr.positions, masses, centre, box=L), L
    return beads, _symbols(t.element), gen()


def mapped(folder: Path, radiation: str = "xray", deuterate=(), q_max: float = POINT_Q_MAX, bins: int = 60,
           frames: str | None = None) -> dict:
    """I(q)/V of the atomistic run mapped to beads, with the CG model's bead weights: the same beads and weights as
    the CG run, so the difference from it is the CG model's alone (against :func:`atomistic`, the difference is
    the point-bead approximation)."""
    beads, symbols, gen = mapped_frames(folder, frames)
    w = bead_weights(beads, symbols, radiation, deuterate)
    w_points = np.array([w[ty] for ty in beads.types])
    rows, nws = [], []
    for x, L in gen:
        nws.append(w_points.sum() / np.prod(L))
        rows.append(intensity(x, L, w_points, q_max, bins))
    rows = np.array(rows)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(rows, axis=0)
    se = _nan_block_se(rows)
    q = (np.arange(bins) + 0.5) * q_max / bins
    keep = ~np.isnan(mean)
    return {"q": q[keep], "I_cm": mean[keep] * TO_CM[radiation], "I_cm_se": se[keep] * TO_CM[radiation],
            "frames": len(rows), "radiation": radiation, "weight_density_A3": float(np.mean(nws))}


def s0_target(folder: Path, say=print) -> dict:
    """The compressibility target of a CG folder: :func:`s_lowest` of its bead-mapped atomistic frames, cached
    in ``kappa_target.json``."""
    folder = Path(folder)
    path = folder / "kappa_target.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    say("measuring the atomistic S_NN on the lowest k (the compressibility target) …")
    beads, _sym, gen = mapped_frames(folder)
    out = s_lowest(gen)
    rec = json.loads((folder / "cg.json").read_text(encoding="utf-8"))
    tgt = json.loads((folder / "target.json").read_text(encoding="utf-8"))
    T = float(rec.get("T") or 0)
    if T and tgt.get("volume"):
        out["kappa_T_GPa"] = kappa_from_s0(out["S0"], beads.n / float(tgt["volume"]), T)
    path.write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def from_frames(frames, types, weights: dict[str, float], q_max: float = POINT_Q_MAX, bins: int = 60,
                per_bin: int = 400, radiation: str = "xray") -> dict:
    """S(q) and I(q) of CG frames. ``frames``: iterable of (positions (n, 3), box lengths (3,)); ``types``: each
    bead's type. Returns q, S, S_se (from four blocks of frames), I per bead, q_min and the weights."""
    types = np.asarray(types).astype(str)
    names = sorted(set(types))
    conc = {t: float(np.mean(types == t)) for t in names}
    rows, irows, kset, L0, n_frames = [], [], None, None, 0
    w_points = np.array([weights[t] for t in types])
    for x, L in frames:
        L = np.asarray(L, float)
        if kset is None:
            L0 = L
            kset = k_vectors(np.diag(L), q_max, bins, per_bin)
        elif np.abs(L / L0 - 1).max() > 1e-3:
            raise ScatteringError("the box changes between frames (an NPT run): use a run at constant volume")
        frame = SimpleNamespace(cell=SimpleNamespace(matrix=np.diag(L), pbc=(True, True, True)), positions=x,
                                particles={"element": types})
        q, part = partials_direct(frame, q_max, bins, per_bin, kset=kset)
        mean_w = sum(conc[t] * weights[t] for t in names)
        mean_w2 = sum(conc[t] * weights[t] ** 2 for t in names)
        tot = np.zeros(bins)
        for (a, b), s in part.items():
            tot += (1.0 if a == b else 2.0) * weights[a] * weights[b] * s
        rows.append(1.0 + (tot - mean_w2) / mean_w ** 2)
        irows.append(intensity(x, L, w_points, q_max, bins, kset=kset))
        n_frames += 1
    if not n_frames:
        raise ScatteringError("no frames")
    rows = np.array(rows)
    with warnings.catch_warnings():                           # shells with no k: NaN, dropped below
        warnings.simplefilter("ignore", RuntimeWarning)
        S = np.nanmean(rows, axis=0)
    se = block_se(rows) if n_frames >= 4 else np.full(bins, np.nan)
    mean_w = sum(conc[t] * weights[t] for t in names)
    mean_w2 = sum(conc[t] * weights[t] ** 2 for t in names)
    q_min = float(2 * np.pi / L0.max())
    keep = ~np.isnan(S)
    n_w = float(w_points.sum() / np.prod(L0))
    irows = np.array(irows) * TO_CM.get(radiation, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        i_cm = np.nanmean(irows, axis=0)
    i_se = block_se(irows) if n_frames >= 4 else np.full(bins, np.nan)
    return {"q": q[keep], "S": S[keep], "S_se": se[keep], "I_per_bead": (mean_w ** 2 * (S - 1) + mean_w2)[keep],
            "I_cm": i_cm[keep], "I_cm_se": i_se[keep], "weight_density_A3": n_w,
            "q_min": q_min, "frames": n_frames, "weights": weights, "fractions": conc, "point_q_max": POINT_Q_MAX}


def saxs(folder: Path, dump: Path | None = None, radiation: str = "xray", deuterate=(), q_max: float = POINT_Q_MAX,
         bins: int = 60, every: int = 1, start: int = 0, say=print) -> dict:
    """S(q) of a CG folder's run: by default the converged model's NVT check (``final/nvt/cg.dump``), or any
    ``dump`` of the same beads (e.g. a big melt made from the model). Writes ``saxs.json`` and ``saxs.csv`` beside
    the dump."""
    from . import ibi
    from .workflow import _load, _topology
    folder = Path(folder)
    rec, beads, _m, _t, _x, _L = _load(folder)
    dump = Path(dump) if dump else folder / "final" / "nvt" / "cg.dump"
    if not dump.exists():
        raise ScatteringError(f"{dump} not found (run cg-check first, or give a dump)")
    t = _topology(Path(rec["data"]))
    symbols = _symbols(t.element)
    w = bead_weights(beads, symbols, radiation, deuterate)
    lohi = ibi._box_lo_hi(dump)
    L = np.array([b - a for a, b in lohi])

    def frames():
        for i, (_ts, x, _) in enumerate(ibi.read_cg_dump(dump)):
            if i >= start and (i - start) % every == 0:
                if len(x) != beads.n:
                    raise ScatteringError(f"{dump}: {len(x)} beads, the mapping gives {beads.n} (a replicated box "
                                          "needs its own CG folder)")
                yield x, L
    if q_max > POINT_Q_MAX:
        say(f"note: above q = {POINT_Q_MAX} Å⁻¹ the beads' own size matters, which point beads leave out")
    out = from_frames(frames(), beads.types, w, q_max=q_max, bins=bins, radiation=radiation)
    out.update(radiation=radiation, deuterate=sorted(deuterate), dump=str(dump))
    base = dump.parent
    (base / "saxs.json").write_text(json.dumps(out, indent=1, default=_jsonable), encoding="utf-8")
    np.savetxt(base / "saxs.csv", np.column_stack([out["q"], out["S"], out["S_se"], out["I_per_bead"], out["I_cm"],
                                                   out["I_cm_se"]]),
               delimiter=",", header="q_A-1,S,S_se,I_per_bead,I_cm-1,I_cm-1_se", comments="")
    return out


LOW_N = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, -1, 0], [1, 0, -1],
                  [0, 1, -1]], float)


def s_lowest(frames) -> dict:
    """The number structure factor S_NN = |Σ exp(i k·r)|² / N on a box's lowest k (|n| = 1 and √2: nine vectors
    per frame), averaged over frames: the compressibility target of IBI (S_NN(0) = ρ kT κ_T). ``frames``: (positions,
    box lengths) of an orthorhombic box. Measured the same way on the CG run and on the bead-mapped atomistic run,
    which have the same mean box, so the finite-box q (2π/L, not 0) is the same for both. Returns S0, its SE (four
    blocks), q (the mean |k|) and the frame count."""
    vals, qs = [], []
    for x, L in frames:
        L = np.asarray(L, float)
        k = 2 * np.pi * LOW_N / L
        frac = np.asarray(x, float) / L
        ph = 2 * np.pi * frac @ LOW_N.T
        a = np.cos(ph).sum(axis=0) ** 2 + np.sin(ph).sum(axis=0) ** 2
        vals.append(a.mean() / len(x))
        qs.append(np.linalg.norm(k, axis=1).mean())
    vals = np.array(vals)
    if not len(vals):
        raise ScatteringError("no frames")
    blocks = [b.mean() for b in np.array_split(vals, min(4, max(1, len(vals) // 2)))]
    se = float(np.std(blocks, ddof=1) / np.sqrt(len(blocks))) if len(blocks) > 1 else float("nan")
    return {"S0": float(vals.mean()), "S0_se": se, "q": float(np.mean(qs)), "frames": int(len(vals))}


def kappa_from_s0(s0: float, n_per_A3: float, T: float) -> float:
    """κ_T in GPa⁻¹ from S_NN(0) = ρ kT κ_T."""
    return float(s0 / (n_per_A3 * 1.380649e-23 * T * 1e30) * 1e9)


def kappa_T(i_cm: float, radiation: str, weight_density: float, T: float) -> float:
    """Isothermal compressibility, GPa⁻¹, from I(q→0)/V = n_w² kT κ_T (n_w: scattering weight per Å³, so electrons
    per Å³ for X-rays). Taken at the lowest q a box gives, which for a melt is already on the flat low-q plateau;
    labelled as such, not an extrapolation."""
    kB = 1.380649e-23
    i_w = i_cm / TO_CM[radiation]                       # weight² per Å³
    kT_pa_A3 = kB * T * 1e30                            # J = Pa·m³ = 1e30 Pa·Å³
    return float(i_w / (weight_density ** 2 * kT_pa_A3) * 1e9)


def _nan_block_se(rows: np.ndarray, blocks: int = 4) -> np.ndarray:
    """:func:`block_se` where a shell can be empty in some frames (an NPT box: its k move between shells)."""
    rows = np.asarray(rows, float)
    blocks = min(blocks, len(rows) // 2)
    if blocks < 2:
        return np.full(rows.shape[1], np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        means = np.array([np.nanmean(b, axis=0) for b in np.array_split(rows, blocks)])
        return np.nanstd(means, axis=0, ddof=1) / np.sqrt(np.sum(~np.isnan(means), axis=0))


def _symbols(element) -> np.ndarray:
    """Element symbols from atomic numbers (the data file's masses → elements, as the mapping uses)."""
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetElementSymbol(int(z)) for z in element])


def _jsonable(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    return float(o)
