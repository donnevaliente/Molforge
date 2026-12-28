"""Gas-phase thermochemistry from a geometry, masses and harmonic frequencies (Si/B stage 0, 2026-11-25).

G(T) = E_el + ZPE + H_corr(T) - T S(T), each from the rigid rotor and harmonic oscillator. The vibrational
entropy uses Grimme's quasi-RRHO interpolation (Chem. Eur. J. 18 (2012) 9955): below about 100 cm-1 a mode's entropy
goes over to that of a free rotor with the same moment, so that soft modes do not blow up the entropy. The weighting is
w = 1 / (1 + (w0/w)^4), w0 = 100 cm-1, with B_av = 1e-44 kg m^2. This is ORCA's own default treatment, and the tests
compare it with ORCA. Imaginary modes (a transition state's reaction mode) are left out.

The translational entropy is for an ideal gas at ``standard`` "1atm" (1 atm) or "1M" (1 mol/L, the usual reference for
a reaction in solution or the condensed phase). The difference is RT ln(RT/p°) per molecule, about 1.89 kcal/mol at
298 K and 3.8 kcal/mol at 600 K, and it matters for a bimolecular barrier measured from separated reactants.
"""
from __future__ import annotations

import math

import numpy as np

KB = 1.380649e-23          # J/K
H = 6.62607015e-34         # J s
C = 2.99792458e10          # cm/s
NA = 6.02214076e23
R_KCAL = 1.987204259e-3    # kcal/(mol K)
HARTREE_KCAL = 627.509474
AMU = 1.66053906660e-27    # kg
ANG = 1e-10
W0 = 100.0                 # cm-1, Grimme's qRRHO crossover
B_AV = 1e-44               # kg m^2


def _moments(masses: np.ndarray, xyz: np.ndarray) -> np.ndarray:
    m = np.asarray(masses, float)
    x = np.asarray(xyz, float)
    c = x - (m[:, None] * x).sum(0) / m.sum()
    inertia = np.zeros((3, 3))
    for mi, r in zip(m, c):
        inertia += mi * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    return np.sort(np.linalg.eigvalsh(inertia)) * AMU * ANG ** 2           # kg m^2


def thermo(energy_hartree: float, masses, xyz, freqs_cm, T: float, symmetry: int = 1, standard: str = "1M",
           multiplicity: int = 1) -> dict:
    """Thermochemistry at ``T`` (K). ``freqs_cm``: the vibrational frequencies (imaginary ones negative; left out).
    Returns kcal/mol corrections and G in Hartree."""
    m = np.asarray(masses, float)
    f = np.asarray([w for w in freqs_cm if w > 0], float)
    kT = KB * T
    # translation (ideal gas)
    mass = m.sum() * AMU
    p = 101325.0 if standard == "1atm" else 1000.0 * NA * KB * T     # 1 mol/L as a pressure: c R T
    if standard not in ("1atm", "1M"):
        raise ValueError("standard is '1atm' or '1M'")
    q_t = (2 * math.pi * mass * kT / H ** 2) ** 1.5 * kT / p
    s_t = R_KCAL * (math.log(q_t) + 2.5)
    h_t = 2.5 * R_KCAL * T                                              # includes pV = RT
    # rotation
    moments = _moments(m, xyz)
    linear = moments[0] < 1e-3 * moments[2]
    if len(m) == 1:
        s_r, h_r = 0.0, 0.0
    elif linear:
        q_r = 8 * math.pi ** 2 * moments[2] * kT / (symmetry * H ** 2)
        s_r, h_r = R_KCAL * (math.log(q_r) + 1), R_KCAL * T
    else:
        q_r = math.sqrt(math.pi * np.prod(moments)) / symmetry * (8 * math.pi ** 2 * kT / H ** 2) ** 1.5
        s_r, h_r = R_KCAL * (math.log(q_r) + 1.5), 1.5 * R_KCAL * T
    # vibration: harmonic energies, qRRHO entropies
    theta = H * C * f / KB                                              # K
    zpe = float((0.5 * R_KCAL * theta).sum())
    x = theta / T
    e_vib = float((R_KCAL * theta / np.expm1(x)).sum()) if len(f) else 0.0
    s_harm = R_KCAL * (x / np.expm1(x) - np.log1p(-np.exp(-x)))
    mu = H / (8 * math.pi ** 2 * C * f)                                 # kg m^2, the mode's moment
    mu_eff = mu * B_AV / (mu + B_AV)
    s_free = R_KCAL * (0.5 + np.log(np.sqrt(8 * math.pi ** 3 * mu_eff * kT / H ** 2)))
    w = 1.0 / (1.0 + (W0 / f) ** 4)
    s_v = float((w * s_harm + (1 - w) * s_free).sum()) if len(f) else 0.0
    s_el = R_KCAL * math.log(multiplicity)
    h_corr = zpe + e_vib + h_t + h_r
    s = s_t + s_r + s_v + s_el
    g_corr = h_corr - T * s
    return {"T": T, "standard": standard, "zpe_kcal": zpe, "h_corr_kcal": h_corr, "s_kcal_K": s,
            "g_corr_kcal": g_corr, "G_hartree": energy_hartree + g_corr / HARTREE_KCAL,
            "H_hartree": energy_hartree + h_corr / HARTREE_KCAL, "n_imaginary": int(sum(1 for w_ in freqs_cm if w_ < 0)),
            "linear": bool(linear)}


def eyring_rate(dg_kcal: float, T: float) -> float:
    """k = (kB T / h) exp(-ΔG‡ / RT), per second (transmission coefficient 1)."""
    return KB * T / H * math.exp(-dg_kcal / (R_KCAL * T))


def dg_for_rate(k_per_s: float, T: float) -> float:
    """The ΔG‡ (kcal/mol) that gives rate ``k_per_s`` at ``T``: one event per site per ns at 600 K is about 11.2."""
    return R_KCAL * T * math.log(KB * T / (H * k_per_s))


def arrhenius_from(dh_kcal: float, ds_kcal_K: float, T: float) -> dict:
    """Arrhenius parameters equivalent to the Eyring rate at ``T`` (transition state theory, unimolecular):
    Ea = ΔH‡ + RT, A = e (kB T / h) exp(ΔS‡ / R)."""
    return {"Ea_kcal": dh_kcal + R_KCAL * T, "A_per_s": math.e * KB * T / H * math.exp(ds_kcal_K / R_KCAL), "T_ref": T}
