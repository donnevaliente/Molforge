"""A rigid framework for sorption (ADR-0039 §1): a crystal held fixed, its atoms given Lennard-Jones sites and charges
by element from a published framework model, written as a LAMMPS data file beside the sorbate's molecule template.

Framework models are data with a source. TraPPE-zeo (Bai, Tsapatsis and Siepmann, J. Phys. Chem. C 2013, 117,
24375) ships as a stub: its method is known (14 Å cutoff, analytic tail corrections, Ewald, Lorentz–Berthelot mixing:
TraPPE website), but its Si and O values must be read from the paper's table and given as a model file
(``load_model``) before it can be used. MolForge does not fill them in from memory.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..build.crystal import Crystal, lower_triangular
from .sorbates import K_TO_KCAL, Sorbate

MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Si": 28.085, "Al": 26.982, "Na": 22.990, "He": 4.0026,
        "P": 30.974, "S": 32.06, "Zn": 65.38, "Cu": 63.546, "Ar": 39.948}
SYMBOL = {1: "H", 2: "He", 6: "C", 7: "N", 8: "O", 11: "Na", 13: "Al", 14: "Si", 15: "P", 16: "S", 18: "Ar", 29: "Cu",
          30: "Zn"}
AVOGADRO = 6.02214076e23


class FrameworkError(ValueError):
    pass


@dataclass(frozen=True)
class FrameworkModel:
    name: str
    sites: dict[str, tuple[float, float, float]]    # element -> (eps/k_B in K, sigma in Å, charge in e)
    cutoff: float                                   # Å
    tail: bool                                      # analytic tail corrections
    source: str
    checked: bool = False                           # values compared with the primary source by the user
    notes: tuple[str, ...] = field(default_factory=tuple)
    cross: dict = field(default_factory=dict)       # sorbate site label -> element -> (eps/k_B in K, sigma)


TRAPPE_ZEO_METHOD = dict(cutoff=14.0, tail=True)
TRAPPE_ZEO_SOURCE = ("Bai, P.; Tsapatsis, M.; Siepmann, J. I. J. Phys. Chem. C 2013, 117, 24375–24387 "
                     "(method: TraPPE website)")


def load_model(path: str | Path) -> FrameworkModel:
    """A framework model from a JSON file::

        {"name": "TraPPE-zeo", "source": "Bai et al. 2013, Table 1", "cutoff": 14.0, "tail": true,
         "checked": true, "sites": {"Si": {"eps_K": ..., "sigma": ..., "charge": ...}, "O": {...}},
         "cross": {"He": {"O": {"eps_K": ..., "sigma": ...}, "Si": {"eps_K": 0, "sigma": 1}}}}

    ``cross`` sets a sorbate site's interaction with a framework element directly (instead of mixing); helium needs
    one for every framework element, from the source the void fraction is meant to reproduce.
    """
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    try:
        sites = {el: (float(v["eps_K"]), float(v["sigma"]), float(v["charge"])) for el, v in d["sites"].items()}
        src = str(d["source"]).strip()
    except (KeyError, TypeError, ValueError) as e:
        raise FrameworkError(f"{Path(path).name}: a model needs 'source' and, per element, eps_K, sigma and charge "
                             f"({e})") from e
    if not src:
        raise FrameworkError(f"{Path(path).name}: the model's 'source' is empty; every parameter needs one")
    try:
        cross = {lab: {el: (float(v["eps_K"]), float(v["sigma"])) for el, v in per.items()}
                 for lab, per in d.get("cross", {}).items()}
    except (KeyError, TypeError, ValueError, AttributeError) as e:
        raise FrameworkError(f"{Path(path).name}: 'cross' terms need eps_K and sigma per element ({e})") from e
    return FrameworkModel(str(d.get("name", Path(path).stem)), sites, float(d.get("cutoff", 14.0)),
                          bool(d.get("tail", True)), src, bool(d.get("checked", False)), cross=cross)


TRAPPE_ZEO_SOURCE = ("Bai, Tsapatsis and Siepmann, J. Phys. Chem. C 2013, 117, 24375-24387 (doi 10.1021/jp4074224), "
                     "Table 2: TraPPE-zeo; with a 14 Å cutoff, analytic tail corrections, Ewald and Lorentz-Berthelot "
                     "mixing (the paper's methods); MFI there is van Koningsveld et al. 1987 in a 2 × 2 × 3 box")


def trappe_zeo() -> FrameworkModel:
    """TraPPE-zeo for all-silica zeolites, read from the paper's Table 2 (2026-12-11): O ε/k_B 53 K, σ 3.30 Å,
    q −0.75; Si ε/k_B 22 K, σ 2.3 Å, q = −2q_O = +1.50. The table's subscripts give the precision of the fit (the
    last grid spacing): 53 ± 2 K, 3.30 ± 0.04 Å, −0.75 ± 0.02 e; 22 ± 2 K, 2.3 ± 0.1 Å."""
    return FrameworkModel("TraPPE-zeo", {"Si": (22.0, 2.3, 1.5), "O": (53.0, 3.30, -0.75)}, 14.0, True,
                          TRAPPE_ZEO_SOURCE, False,
                          ("values transcribed from Table 2 of the paper; checked=False until the user confirms",
                           "Si-only or O-only CIF labels are fine; any other element is refused"))


# --------------------------------------------------------------------------- geometry
def widths(cell: np.ndarray) -> np.ndarray:
    """Perpendicular widths of a cell (Å)."""
    a, b, c = np.asarray(cell, float)
    v = abs(float(np.dot(a, np.cross(b, c))))
    return np.array([v / np.linalg.norm(np.cross(b, c)), v / np.linalg.norm(np.cross(c, a)),
                     v / np.linalg.norm(np.cross(a, b))])


def repeats_for(cell: np.ndarray, cutoff: float) -> tuple[int, int, int]:
    """The smallest repeats that make every width at least twice the cutoff (minimum image)."""
    w = widths(cell)
    return tuple(int(math.ceil(2.0 * cutoff / x - 1e-9)) for x in w)


def check_widths(cell: np.ndarray, cutoff: float) -> None:
    w = widths(cell)
    if (w < 2.0 * cutoff - 1e-6).any():
        raise FrameworkError(f"the cell's widths {np.round(w, 2).tolist()} Å are below twice the cutoff "
                             f"({2 * cutoff:g} Å): use a supercell of at least {repeats_for(cell, cutoff)} repeats")


# --------------------------------------------------------------------------- the LAMMPS files
@dataclass
class System:
    folder: Path
    types: list[str]                     # type labels, 1-based order
    framework_types: list[int]
    sorbate_types: list[int]
    site_types: list[int]                # the LAMMPS type of each sorbate site
    params: dict[int, tuple[float, float, float]]   # type -> (eps kcal/mol, sigma, charge of the type)
    volume: float                        # Å³
    framework_mass: float                # g/mol (per simulation cell)
    n_framework: int
    charged: bool
    cutoff: float
    tail: bool
    molecule: bool
    cells: int = 1                       # unit cells in the simulation cell
    framework_charged: bool = False      # the framework carries charges (LAMMPS can size Ewald from them)
    lengths: tuple = (0.0, 0.0, 0.0)     # lx, ly, lz of the LAMMPS cell (Å)
    pair_overrides: dict = field(default_factory=dict)

    @property
    def framework_density(self) -> float:
        """kg/m³."""
        return self.framework_mass / AVOGADRO * 1e-3 / (self.volume * 1e-30)


def write_system(folder: Path, crystal: Crystal, model: FrameworkModel, sorbate: Sorbate, cells: int = 1,
                 preplaced: list[np.ndarray] | None = None, pair_overrides: dict | None = None) -> System:
    """``system.data`` (the framework, plus any ``preplaced`` sorbate molecules, each an (n_sites, 3) array) and
    ``sorbate.mol`` in ``folder``."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    check_widths(crystal.cell, model.cutoff)
    tri, rot = lower_triangular(crystal.cell)
    elements = [SYMBOL.get(int(z)) for z in crystal.z]
    missing = sorted({e or str(z) for e, z in zip(elements, crystal.z) if e not in model.sites})
    if missing:
        raise FrameworkError(f"the model {model.name} has no parameters for {', '.join(missing)}")
    fw_el = sorted(set(elements), key=elements.index)
    types = list(fw_el)
    params = {i + 1: (model.sites[e][0] * K_TO_KCAL, model.sites[e][1], model.sites[e][2]) for i, e in enumerate(fw_el)}
    site_types, sorb_types = [], []
    for s in sorbate.sites:
        if s.label not in types:
            types.append(s.label)
            params[len(types)] = (s.eps, s.sigma, s.charge)
            sorb_types.append(len(types))
        site_types.append(types.index(s.label) + 1)
    over = dict(pair_overrides or {})
    for s in sorbate.sites:
        per = model.cross.get(s.label, {})
        if sorbate.needs_cross and set(fw_el) - set(per):
            raise FrameworkError(f"{sorbate.name}: the model {model.name} gives no {s.label}-framework terms for "
                                 f"{', '.join(sorted(set(fw_el) - set(per)))} ('cross' in the model file, with a source)")
        for el, (e_k, sig) in per.items():
            if el in fw_el:
                over[(types.index(el) + 1, types.index(s.label) + 1)] = (e_k * K_TO_KCAL, sig)
    masses = {i + 1: (MASS[t] if t in fw_el else next(s.mass for s in sorbate.sites if s.label == t))
              for i, t in enumerate(types)}
    xyz = (crystal.frac @ tri)
    q_fw = np.array([model.sites[e][2] for e in elements])
    if abs(q_fw.sum()) > 1e-4:
        raise FrameworkError(f"the framework's charges sum to {q_fw.sum():+.4f} e: a periodic framework must be neutral")
    # an uncharged sorbate never feels the framework's charges: they are dropped (exact), so no k-space is needed
    use_q = sorbate.charged
    rows = []
    for i, (e, r) in enumerate(zip(elements, xyz)):
        rows.append((i + 1, 0, types.index(e) + 1, q_fw[i] if use_q else 0.0, *r))
    bonds = []
    n = len(rows)
    for m, pos in enumerate(preplaced or []):
        mol = m + 1
        base = n
        for s, t, p in zip(sorbate.sites, site_types, np.asarray(pos, float)):
            n += 1
            rows.append((n, mol, t, s.charge, *p))
        bonds += [(base + i + 1, base + j + 1) for i, j in sorbate.bonds]
    mol_style = sorbate.is_molecule
    lx, ly, lz = tri[0, 0], tri[1, 1], tri[2, 2]
    xy, xz, yz = tri[1, 0], tri[2, 0], tri[2, 1]
    head = [f"MolForge sorption system: {crystal.name} ({model.name}) + {sorbate.key}".encode("ascii", "replace").decode(), "",
            f"{len(rows)} atoms", f"{len(types)} atom types"]
    if mol_style:
        head += [f"{len(bonds)} bonds", "1 bond types", "2 extra bond per atom", "4 extra special per atom"]
    head += ["", f"0.0 {lx:.8f} xlo xhi", f"0.0 {ly:.8f} ylo yhi", f"0.0 {lz:.8f} zlo zhi"]
    if any(abs(v) > 1e-10 for v in (xy, xz, yz)):
        head.append(f"{xy:.8f} {xz:.8f} {yz:.8f} xy xz yz")
    body = ["", "Masses", ""] + [f"{t} {masses[t]:.4f}  # {types[t - 1]}" for t in masses]
    body += ["", "Atoms # full", ""] + [f"{a} {mol} {t} {q:.6f} {x:.8f} {y:.8f} {z:.8f}"
                                         for a, mol, t, q, x, y, z in rows]
    if bonds:
        body += ["", "Bonds", ""] + [f"{k + 1} 1 {i} {j}" for k, (i, j) in enumerate(bonds)]
    (folder / "system.data").write_text("\n".join(head + body) + "\n", encoding="ascii", newline="\n")
    if mol_style:
        c = sorbate.coords() - sorbate.coords().mean(axis=0)
        mol = [f"# {sorbate.name}: {sorbate.reference}".encode("ascii", "replace").decode(), "", f"{sorbate.n_sites} atoms"]
        if sorbate.bonds:
            mol.append(f"{len(sorbate.bonds)} bonds")
        mol += ["", "Coords", ""] + [f"{i + 1} {x:.6f} {y:.6f} {z:.6f}" for i, (x, y, z) in enumerate(c)]
        mol += ["", "Types", ""] + [f"{i + 1} {t}" for i, t in enumerate(site_types)]
        mol += ["", "Charges", ""] + [f"{i + 1} {s.charge:.6f}" for i, s in enumerate(sorbate.sites)]
        mol += ["", "Masses", ""] + [f"{i + 1} {s.mass:.4f}" for i, s in enumerate(sorbate.sites)]
        if sorbate.bonds:
            mol += ["", "Bonds", ""] + [f"{k + 1} 1 {i + 1} {j + 1}" for k, (i, j) in enumerate(sorbate.bonds)]
        (folder / "sorbate.mol").write_text("\n".join(mol) + "\n", encoding="ascii", newline="\n")
    vol = abs(float(np.linalg.det(tri)))
    fw_mass = sum(MASS[e] for e in elements)
    return System(folder, types, list(range(1, len(fw_el) + 1)), sorb_types, site_types, params, vol, fw_mass,
                  len(elements), use_q, model.cutoff, model.tail, mol_style, cells=cells,
                  framework_charged=bool(use_q and np.abs(q_fw).max() > 0), lengths=(lx, ly, lz),
                  pair_overrides=over)
