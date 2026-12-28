"""Sorbate models (ADR-0039 §4): published models only, each with its source.

TraPPE values were read from the TraPPE website's own parameter tables (``scripts/download_parameters.php``,
molecule ids 1, 116, 117; trappe.oit.umn.edu, 2026-12-10). That site also states TraPPE's convention for these
models: Lennard-Jones with Lorentz–Berthelot mixing, analytic tail corrections, Ewald for the charges.

A sorbate is rigid: in pure Monte Carlo it is inserted, deleted, translated and rotated whole from its LAMMPS
``molecule`` template, so its geometry never changes. Intramolecular pairs are excluded through the template's
bonds (``special_bonds lj/coul 0 0 0``), so a lone molecule has no self-energy and an insertion costs only its
interaction with the rest.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

K_TO_KCAL = 0.0019872043   # k_B in kcal/(mol K)

TRAPPE_SITE = "TraPPE website parameter tables, trappe.oit.umn.edu (read 2026-12-10)"


@dataclass(frozen=True)
class Site:
    label: str             # LAMMPS type label, unique across the library
    element: str           # "" for a massless charge site
    mass: float            # g/mol
    eps_K: float           # epsilon / k_B
    sigma: float           # Å
    charge: float          # e
    xyz: tuple[float, float, float]

    @property
    def eps(self) -> float:
        """ε in kcal/mol."""
        return self.eps_K * K_TO_KCAL


@dataclass(frozen=True)
class Sorbate:
    key: str
    name: str
    sites: tuple[Site, ...]
    bonds: tuple[tuple[int, int], ...]          # 0-based site pairs; used only to exclude intramolecular pairs
    source: str
    reference: str
    checked: bool = True                        # parameters read from a primary or official source
    notes: tuple[str, ...] = field(default_factory=tuple)
    needs_cross: bool = False                   # its interactions come only from the framework model's
                                                # 'cross' terms (helium for void fractions)

    @property
    def n_sites(self) -> int:
        return len(self.sites)

    @property
    def mass(self) -> float:
        return sum(s.mass for s in self.sites if s.element)

    @property
    def charged(self) -> bool:
        return any(abs(s.charge) > 0 for s in self.sites)

    @property
    def is_molecule(self) -> bool:
        """More than one site: exchanged and moved as a molecule (``fix gcmc ... mol``)."""
        return self.n_sites > 1

    def coords(self) -> np.ndarray:
        return np.array([s.xyz for s in self.sites], float)


def _linear(labels, elements, masses, eps, sig, q, d):
    """Sites on the x axis at the distances ``d`` from the first."""
    return tuple(Site(lb, el, m, e, s, c, (x, 0.0, 0.0))
                 for lb, el, m, e, s, c, x in zip(labels, elements, masses, eps, sig, q, d))


LIBRARY: dict[str, Sorbate] = {
    "ch4": Sorbate(
        "ch4", "methane (TraPPE-UA, one site)",
        (Site("CH4", "C", 16.043, 148.0, 3.73, 0.0, (0.0, 0.0, 0.0)),),
        (), TRAPPE_SITE, "Martin, M. G.; Siepmann, J. I. J. Phys. Chem. B 1998, 102, 2569–2577"),
    "co2": Sorbate(
        "co2", "carbon dioxide (TraPPE, rigid, linear)",
        _linear(("CO2_O", "CO2_C", "CO2_O"), ("O", "C", "O"), (15.999, 12.011, 15.999), (79.0, 27.0, 79.0),
                (3.05, 2.80, 3.05), (-0.35, 0.70, -0.35), (-1.16, 0.0, 1.16)),
        ((0, 1), (1, 2)), TRAPPE_SITE,
        "Potoff, J. J.; Siepmann, J. I. AIChE J. 2001, 47, 1676–1682 (citation to be checked against the article)"),
    "n2": Sorbate(
        "n2", "nitrogen (TraPPE, rigid, with a centre charge site)",
        _linear(("N2_N", "N2_M", "N2_N"), ("N", "", "N"), (14.007, 0.001, 14.007), (36.0, 0.0, 36.0),
                (3.31, 1.0, 3.31), (-0.482, 0.964, -0.482), (-0.55, 0.0, 0.55)),
        ((0, 1), (1, 2)), TRAPPE_SITE,
        "Potoff, J. J.; Siepmann, J. I. AIChE J. 2001, 47, 1676–1682 (citation to be checked against the article)",
        notes=("the centre site M is massless in TraPPE; MolForge gives it 0.001 g/mol because LAMMPS needs a "
               "positive mass (pure Monte Carlo never integrates it), and σ 1.0 Å with ε 0 (TraPPE lists 0, 0)",)),
    "o2": Sorbate(
        "o2", "oxygen (TraPPE, rigid, with a centre charge site)",
        _linear(("O2_O", "O2_M", "O2_O"), ("O", "", "O"), (15.999, 0.001, 15.999), (49.0, 0.0, 49.0),
                (3.02, 1.0, 3.02), (-0.113, 0.226, -0.113), (-0.605, 0.0, 0.605)),
        ((0, 1), (1, 2)),
        "Zhang and Siepmann 2006, §3 (model fitted there to the vapour–liquid coexistence curve of neat O2)",
        "Zhang, L.; Siepmann, J. I. Theor. Chem. Acc. 2006, 115, 391–397",
        notes=("d(O–O) 1.21 Å, σ 3.02 Å, ε/k 49 K, q(O) −0.113 e, +0.226 e at the bond centre, as in the paper",
               "the centre site M is massless in the model; MolForge gives it 0.001 g/mol and σ 1.0 Å with ε 0, "
               "as for N2")),
    "he": Sorbate(
        "he", "helium (one site), for the void fraction",
        (Site("He", "He", 4.0026, 0.0, 1.0, 0.0, (0.0, 0.0, 0.0)),),
        (), "per host: the helium-framework cross terms of the framework model file ('cross'), with their source",
        "for silicalite, Talu and Myers, AIChE J. 2001, 47, 1160 give He-O terms (to be read from the paper)",
        checked=False, needs_cross=True,
        notes=("helium-helium interactions are off; a void fraction needs the model's helium-framework terms",)),
}


class SorbateError(ValueError):
    pass


def sorbate(key: str) -> Sorbate:
    try:
        return LIBRARY[key.lower()]
    except KeyError:
        raise SorbateError(f"no sorbate {key!r}; the library has {', '.join(LIBRARY)}") from None
