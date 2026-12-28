"""Analysis of sorption runs (ADR-0039 §2): loadings with block SEs and a drift check, the isosteric heat by the
fluctuation formula, the excess loading, Henry constants and void fractions from Widom insertion.

Statistics follow the standing rules: at least the first 25 % of the samples are dropped, more when the loading is
still settling (``equilibration_start``: the start, up to 75 %, that leaves the most independent samples, as in
Chodera 2016); the SE is the block-averaged one (``analysis.stats.block_se``); a point whose two production halves
differ by more than 2 SE is labelled "not equilibrated".
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ..analysis.stats import DROP_FRACTION, block_se
from . import eos

KB_KCAL = 0.0019872043          # kcal/(mol K)
R_KJ = 8.314462618e-3           # kJ/(mol K)
KCAL_KJ = 4.184
AVOGADRO = 6.02214076e23


def read_table(path: Path) -> np.ndarray:
    rows = [ln.split() for ln in Path(path).read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.lstrip().startswith("#")]
    return np.array(rows, float) if rows else np.zeros((0, 0))


def read_samples(path: Path) -> np.ndarray:
    """``samples.txt`` rows (step, N, U, ...) with repeated steps dropped: ``run N every K`` prints the step at each
    chunk boundary twice (end of one chunk, start of the next) with the same N. The later row is kept: its U comes
    from the next chunk's setup, which may have re-sized the k-space (see ``isosteric_heat``)."""
    rows = read_table(path)
    if rows.size == 0 or rows.ndim != 2:
        return rows
    keep = np.ones(len(rows), bool)
    keep[:-1] = rows[:-1, 0] != rows[1:, 0]
    return rows[keep]


def production(x: np.ndarray, drop: float = DROP_FRACTION) -> np.ndarray:
    return np.asarray(x, float)[int(len(x) * drop):]


def equilibration_start(x: np.ndarray, floor: float = DROP_FRACTION, ceiling: float = 0.75, step: float = 0.025
                        ) -> int:
    """The first production sample: of the starts from ``floor`` to ``ceiling`` of the series, the one that leaves
    the most effective independent samples n / g, with g = n·SE²/var (SE block-averaged). A series still rising
    through its first half has a large g there, so the start moves past the rise (Chodera, J. Chem. Theory Comput.
    2016, 12, 1799). Never earlier than ``floor`` (the standing 25 % rule)."""
    x = np.asarray(x, float)
    cands = []
    for f in np.arange(floor, ceiling + 1e-9, step):
        y = x[int(len(x) * f):]
        if len(y) < 16:
            break
        var = float(np.var(y))
        se = block_se(y)[0]
        if np.isfinite(se):
            cands.append((int(len(x) * f), len(y) if var == 0 or se == 0 else var / se ** 2))
    if not cands:
        return int(len(x) * floor)
    best = max(n for _, n in cands)
    # the block SE is itself noisy (±20 %): take the earliest start within that of the best, so a stationary
    # series keeps the floor and only a real rise moves the start
    return next(t0 for t0, n in cands if n >= 0.8 * best)


def drift(x: np.ndarray) -> dict:
    """The two halves of a production series and whether they agree within 2 SE."""
    h = len(x) // 2
    a, b = x[:h], x[h:]
    sa, sb = block_se(a)[0], block_se(b)[0]
    sd = math.hypot(sa, sb) if np.isfinite(sa) and np.isfinite(sb) else float("nan")
    d = float(b.mean() - a.mean()) if h else float("nan")
    ok = bool(np.isfinite(sd) and (abs(d) <= 2 * sd or sd == 0 and d == 0))
    return {"first_half": float(a.mean()) if h else float("nan"), "second_half": float(b.mean()) if h else float("nan"),
            "difference": d, "sigma": sd, "equilibrated": ok}


def segments(steps: np.ndarray, every: int | None = None) -> np.ndarray:
    """Which LAMMPS ``run`` each sample row came from (0, 1, …), from the rows' steps in file order.

    Rows as ``read_samples`` gives them. A new run starts where the step goes back (a continued run's history
    ends) and, with ``run N every K``, at each multiple of K (whose row is the next run's setup)."""
    s = np.asarray(steps, float)
    seg = np.zeros(len(s), int)
    for i in range(1, len(s)):
        new = s[i] <= s[i - 1] or bool(every) and s[i] // every > s[i - 1] // every
        seg[i] = seg[i - 1] + int(new)
    return seg


def isosteric_heat(N: np.ndarray, U: np.ndarray, T: float, blocks: int = 8,
                   groups: np.ndarray | None = None) -> tuple[float, float]:
    """q_st = RT − (⟨UN⟩ − ⟨U⟩⟨N⟩)/(⟨N²⟩ − ⟨N⟩²) in kJ/mol, with a block-jackknife SE. U in kcal/mol.

    The fluctuation formula for a rigid host whose energy is constant; Nicholson and Parsonage (1982). With
    ``groups`` (the run segment of each sample) N and U are centred within each segment first (the within-segment
    regression of U on N), so a constant energy offset between segments drops out. LAMMPS re-sizes PPPM at every
    run's setup, and with the framework's own pairs excluded from the real-space sum the framework's energy then
    moves by a constant (1805.3 kcal/mol between two PPPM sizes in the 2026-12-11 CO2/silicalite runs)."""
    N = np.asarray(N, float)
    U = np.asarray(U, float)
    if groups is not None:
        g = np.asarray(groups)
        N, U = N.copy(), U.copy()
        for k in np.unique(g):
            m = g == k
            N[m] -= N[m].mean()
            U[m] -= U[m].mean()

    def q(n, u):
        vn = np.var(n)
        if vn <= 0:
            return float("nan")
        return R_KJ * T - (np.mean(u * n) - u.mean() * n.mean()) / vn * KCAL_KJ

    full = q(N, U)
    m = len(N) // blocks
    if m < 2:
        return full, float("nan")
    jk = np.array([q(np.delete(N[:m * blocks], np.s_[k * m:(k + 1) * m]),
                     np.delete(U[:m * blocks], np.s_[k * m:(k + 1) * m])) for k in range(blocks)])
    jk = jk[np.isfinite(jk)]
    if len(jk) < 2:
        return full, float("nan")
    se = math.sqrt((len(jk) - 1) / len(jk) * float(np.sum((jk - jk.mean()) ** 2)))
    return full, se


def point(samples: np.ndarray, T: float, P_bar: float, phi: float, gas: str | None, volume_A3: float,
          framework_mass: float, cells: int, pore_volume_A3: float | None = None, every: int | None = None) -> dict:
    """One isotherm point from ``samples.txt`` rows (step, N, U); ``every`` = the input's checkpoint interval
    (``run N every K``), which splits the run into LAMMPS runs for the q_st segments."""
    t0 = equilibration_start(samples[:, 1])
    N = np.asarray(samples[t0:, 1], float)
    U = np.asarray(samples[t0:, 2], float)
    n, se = float(N.mean()), block_se(N)[0]
    per_kg = 1.0 / (framework_mass * 1e-3)          # molecules per cell / (g/mol per cell) -> mol per kg
    out = {"T": T, "P_bar": P_bar, "phi": phi, "fugacity_bar": P_bar * phi, "samples": int(len(N)),
           "N": n, "N_se": se, "per_cell": n / cells, "per_cell_se": se / cells,
           "mol_per_kg": n * per_kg,
           "mol_per_kg_se": se * per_kg, "drift": drift(N),
           "production_from": round(t0 / max(1, len(samples)), 3)}
    out["mmol_per_g"] = out["mol_per_kg"]
    per_L = 1.0 / (volume_A3 * 1e-27 * AVOGADRO)      # molecules in the box -> mol/L of the whole box
    out.update(density_mol_L=n * per_L, density_mol_L_se=se * per_L)
    if gas:
        out["pr_density_mol_L"] = eos.molar_density(gas, T, P_bar) / 1000.0
    q, qse = isosteric_heat(N, U, T, groups=segments(samples[:, 0], every)[t0:])
    out.update(q_st_kJ=q, q_st_se=qse)
    if pore_volume_A3 is not None and gas:
        rho = eos.number_density_A3(gas, T, P_bar)
        bulk = rho * pore_volume_A3
        out.update(excess_N=n - bulk, excess_mol_per_kg=(n - bulk) * per_kg, bulk_in_pores=bulk)
    return out


def widom_weights(mu_ex: np.ndarray, factor: np.ndarray | None, T: float) -> np.ndarray:
    """Each Widom step's mean Boltzmann factor exp(−βμ_ex). ``factor`` is fix widom's second output, that same mean:
    when every insertion of a step underflows, LAMMPS reports the factor as 0 and μ_ex as 0 (not +∞), and that step
    must weigh 0, not 1 (2026-12-21: a 20-insertion test frame in a polymer gave 0 0)."""
    mu = np.asarray(mu_ex, float)
    w = np.exp(-mu / (KB_KCAL * T))
    if factor is not None:
        w = np.where((mu == 0.0) & (np.asarray(factor, float) == 0.0), 0.0, w)
    return w


def boltzmann_factor(mu_ex: np.ndarray, T: float, factor: np.ndarray | None = None) -> tuple[float, float]:
    """⟨exp(−βΔU)⟩ and its block SE from Widom's per-step excess chemical potentials (each step = the same number
    of insertions into the same, unchanging host, so the steps' Boltzmann factors average with equal weight);
    ``factor``, fix widom's own mean Boltzmann factor per step, marks the steps whose insertions all failed."""
    w = widom_weights(mu_ex, factor, T)
    return float(w.mean()), block_se(w)[0]


def henry(mu_ex: np.ndarray, T: float, framework_density: float, factor: np.ndarray | None = None) -> dict:
    """K_H in mol/(kg Pa) and mol/(kg bar): ⟨W⟩/(R T ρ_f), ρ_f in kg/m³."""
    w, se = boltzmann_factor(mu_ex, T, factor)
    k = w / (eos.R * T * framework_density)
    return {"boltzmann": w, "boltzmann_se": se, "K_H_mol_kg_Pa": k, "K_H_mol_kg_Pa_se": k * se / w if w else float("nan"),
            "K_H_mol_kg_bar": k * 1e5, "K_H_mol_kg_bar_se": k * 1e5 * se / w if w else float("nan"),
            "mu_ex_kcal": float(-KB_KCAL * T * math.log(w)) if w > 0 else float("inf")}
