"""Fugacity of the bulk gas (ADR-0039 §4): the Peng–Robinson equation of state.

``fix gcmc`` takes a pressure and one constant fugacity coefficient; it does not compute the fugacity. MolForge
computes φ here for each point and shows it. Peng, D.-Y.; Robinson, D. B. Ind. Eng. Chem. Fundam. 1976, 15, 59–64.

The critical constants and acentric factors are those of Poling, Prausnitz and O'Connell, *The Properties of Gases
and Liquids*, 5th ed. (2001), Appendix A. They are marked ``checked=False`` until checked against the book
(ADR-0039: citations to be checked); a user can pass their own ``Critical``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

R = 8.314462618            # J/(mol K)
BAR = 1.0e5                # Pa
ATM = 101325.0             # Pa


@dataclass(frozen=True)
class Critical:
    name: str
    Tc: float              # K
    Pc: float              # bar
    omega: float           # acentric factor
    source: str
    checked: bool = False


_POLING = "Poling, Prausnitz and O'Connell, The Properties of Gases and Liquids, 5th ed. (2001), Appendix A"
CRITICAL: dict[str, Critical] = {
    "ch4": Critical("methane", 190.56, 45.99, 0.011, _POLING),
    "co2": Critical("carbon dioxide", 304.12, 73.74, 0.225, _POLING),
    "n2": Critical("nitrogen", 126.20, 33.98, 0.037, _POLING),
    "he": Critical("helium-4", 5.19, 2.27, -0.390, _POLING),
}


class EOSError(ValueError):
    pass


def _ab(c: Critical, T: float) -> tuple[float, float]:
    """Peng–Robinson a(T) (Pa m⁶/mol²) and b (m³/mol)."""
    Pc = c.Pc * BAR
    kappa = 0.37464 + 1.54226 * c.omega - 0.26992 * c.omega ** 2
    alpha = (1.0 + kappa * (1.0 - math.sqrt(T / c.Tc))) ** 2
    return 0.45724 * R ** 2 * c.Tc ** 2 / Pc * alpha, 0.07780 * R * c.Tc / Pc


def _gas_z(c: Critical, T: float, P_pa: float) -> tuple[float, float, float]:
    a, b = _ab(c, T)
    A = a * P_pa / (R * T) ** 2
    B = b * P_pa / (R * T)
    roots = np.roots([1.0, -(1.0 - B), A - 3 * B ** 2 - 2 * B, -(A * B - B ** 2 - B ** 3)])
    real = sorted(float(r.real) for r in roots if abs(r.imag) < 1e-10 and r.real > B)
    if not real:
        raise EOSError(f"Peng–Robinson has no gas root for {c.name} at {T} K, {P_pa / BAR:g} bar")
    return real[-1], A, B                       # the largest root is the gas (or supercritical) phase


def compressibility(gas: str | Critical, T: float, P_bar: float) -> float:
    c = critical(gas)
    return _gas_z(c, T, P_bar * BAR)[0]


def fugacity_coefficient(gas: str | Critical, T: float, P_bar: float) -> float:
    """φ = f/P of the pure gas at T (K) and P (bar)."""
    c = critical(gas)
    if P_bar <= 0:
        raise EOSError("the pressure must be positive")
    Z, A, B = _gas_z(c, T, P_bar * BAR)
    s2 = math.sqrt(2.0)
    ln_phi = (Z - 1.0 - math.log(Z - B)
              - A / (2.0 * s2 * B) * math.log((Z + (1.0 + s2) * B) / (Z + (1.0 - s2) * B)))
    return math.exp(ln_phi)


def molar_density(gas: str | Critical, T: float, P_bar: float) -> float:
    """Bulk gas density, mol/m³."""
    return P_bar * BAR / (compressibility(gas, T, P_bar) * R * T)


def number_density_A3(gas: str | Critical, T: float, P_bar: float) -> float:
    """Bulk gas density, molecules per Å³."""
    return molar_density(gas, T, P_bar) * 6.02214076e23 * 1e-30


def second_virial(gas: str | Critical, T: float) -> float:
    """Peng–Robinson's own second virial coefficient b − a/RT (m³/mol), for checks."""
    a, b = _ab(critical(gas), T)
    return b - a / (R * T)


def critical(gas: str | Critical) -> Critical:
    if isinstance(gas, Critical):
        return gas
    try:
        return CRITICAL[gas.lower()]
    except KeyError:
        raise EOSError(f"no critical constants for {gas!r}; known: {', '.join(CRITICAL)} "
                       "(or give your own, with its source)") from None
