"""Glass-transition temperature from a cooling scan: specific volume against temperature (user request 2026-11-22).

Two fits, both reported:

* **Bilinear:** two straight lines joined at Tg (continuous at the break): v = v0 + a (T - Tg) below Tg and
  v0 + b (T - Tg) above. Tg is found by scanning the break on a fine grid with a linear least-squares fit of
  (v0, a, b) at each, then refining between the best grid points. Its uncertainty is from the profile of the sum
  of squares: the range of Tg where SSE rises by the residual variance (delta chi^2 = 1).
* **Hyperbola:** v = v0 + a (T - T0) + b sqrt((T - T0)^2 + c^2). Its asymptotes are the two lines of slopes a - b
  (glass) and a + b (melt), crossing at T0 = Tg; c sets how gradual the transition is. Fitted by non-linear least
  squares started from the bilinear result; Tg's uncertainty from the fit covariance.

The result depends on the temperature range fitted, so ``sensitivity`` repeats both fits over a grid of ranges.
A hyperbola whose T0 lands on the edge of the fitted range has not found a transition; ``sensitivity`` drops it
(with a note) rather than report the edge as Tg. The cooling rate is part of the result: simulated Tg rises with
cooling rate.
"""
from __future__ import annotations

import numpy as np


def _lin_at(T, v, tb):
    X = np.column_stack([np.ones_like(T), np.minimum(T - tb, 0.0), np.maximum(T - tb, 0.0)])
    coef, *_ = np.linalg.lstsq(X, v, rcond=None)
    r = v - X @ coef
    return float(r @ r), coef


def bilinear(T: np.ndarray, v: np.ndarray, margin: float = 20.0) -> dict:
    T, v = np.asarray(T, float), np.asarray(v, float)
    grid = np.linspace(T.min() + margin, T.max() - margin, 600)
    sse = np.array([_lin_at(T, v, tb)[0] for tb in grid])
    k = int(np.argmin(sse))
    fine = np.linspace(grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)], 201)
    fs = np.array([_lin_at(T, v, tb)[0] for tb in fine])
    tg = float(fine[int(np.argmin(fs))])
    best, coef = _lin_at(T, v, tg)
    s2 = best / max(len(T) - 4, 1)                         # residual variance (4 parameters: v0, a, b, Tg)
    ok = grid[sse <= best + s2]
    if not ok.size:                                         # noise-free data: the fine grid beat every coarse point
        ok = np.array([tg])
    return {"Tg": tg, "Tg_lo": float(ok.min()), "Tg_hi": float(ok.max()),
            "Tg_se": float((ok.max() - ok.min()) / 2) if len(ok) > 1 else float(grid[1] - grid[0]),
            "v0": float(coef[0]), "slope_glass": float(coef[1]), "slope_melt": float(coef[2]),
            "rms": float(np.sqrt(best / len(T)))}


def hyperbola(T: np.ndarray, v: np.ndarray, start: dict | None = None) -> dict:
    from scipy.optimize import curve_fit
    T, v = np.asarray(T, float), np.asarray(v, float)
    b0 = start or bilinear(T, v)

    def f(x, v0, a, b, t0, c):
        return v0 + a * (x - t0) + b * np.sqrt((x - t0) ** 2 + c ** 2)

    a0 = (b0["slope_glass"] + b0["slope_melt"]) / 2
    bb = (b0["slope_melt"] - b0["slope_glass"]) / 2
    p0 = (b0["v0"] - bb * 10.0, a0, bb, b0["Tg"], 10.0)
    p, cov = curve_fit(f, T, v, p0=p0, maxfev=40000,
                       bounds=([-np.inf, -np.inf, 0.0, T.min(), 1e-3], [np.inf, np.inf, np.inf, T.max(), 500.0]))
    err = np.sqrt(np.diag(cov))
    r = v - f(T, *p)
    span = T.max() - T.min()
    edge = min(p[3] - T.min(), T.max() - p[3]) < 0.01 * span       # T0 on the edge of the data: not identified
    return {"Tg": float(p[3]), "Tg_se": float(err[3]), "width_c": float(p[4]), "slope_glass": float(p[1] - p[2]),
            "slope_melt": float(p[1] + p[2]), "rms": float(np.sqrt(r @ r / len(T))), "Tg_at_edge": bool(edge),
            "sharp": bool(p[4] < 0.01)}                              # c at its lower bound: the bilinear limit


def sensitivity(T: np.ndarray, v: np.ndarray, lows: list[float], highs: list[float]) -> dict:
    """Both fits over every range [low, high]: Tg per range, and the spread (min, max, sd) per method."""
    T, v = np.asarray(T, float), np.asarray(v, float)
    rows = []
    for lo in lows:
        for hi in highs:
            m = (T >= lo) & (T <= hi)
            if m.sum() < 8:
                continue
            bl = bilinear(T[m], v[m])
            note = None
            try:
                h = hyperbola(T[m], v[m], bl)
                hy = None if h["Tg_at_edge"] else h["Tg"]
                note = "Tg at the edge of the range: not identified" if h["Tg_at_edge"] else None
            except Exception as e:
                hy, note = None, f"fit failed: {e}"
            rows.append({"low": lo, "high": hi, "bilinear": bl["Tg"], "hyperbola": hy, "hyperbola_note": note})
    out = {"ranges": rows}
    for k in ("bilinear", "hyperbola"):
        x = np.array([r[k] for r in rows if r[k] is not None])
        if len(x):
            out[k] = {"min": float(x.min()), "max": float(x.max()), "sd": float(x.std(ddof=1)) if len(x) > 1 else 0.0}
    return out


def replicas(values: list[float]) -> tuple[float, float]:
    """Mean and standard error over replicas (each replica its own network)."""
    x = np.asarray(values, float)
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")
