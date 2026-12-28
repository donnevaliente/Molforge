"""Element tables (symbols, standard atomic weights) from RDKit's periodic table (IUPAC values)."""
from __future__ import annotations

from rdkit import Chem

_PT = Chem.GetPeriodicTable()

SYMBOL: dict[int, str] = {z: _PT.GetElementSymbol(z) for z in range(0, 119)}
SYMBOL[0] = "X"
Z_OF: dict[str, int] = {s: z for z, s in SYMBOL.items()}
Z_OF.update({s.upper(): z for z, s in SYMBOL.items()})
MASS: dict[int, float] = {z: float(_PT.GetAtomicWeight(z)) for z in range(1, 119)}
MASS[0] = 0.0


def element_from_mass(mass: float, tol: float = 0.1) -> int:
    """Best-guess atomic number for a mass (used when reading LAMMPS data files without labels)."""
    best = min(MASS.items(), key=lambda kv: abs(kv[1] - mass) if kv[0] else 1e9)
    return best[0] if abs(best[1] - mass) <= max(tol, 0.01 * mass) else 0


def hill_formula(elements, formal_charges=None) -> str:
    """The molecular formula in Hill order, as RDKit's ``CalcMolFormula`` writes it for explicit atoms (C, then H,
    then the rest alphabetically; with no carbon, all alphabetically), with the net formal charge appended ("+",
    "-2"). Counted from the elements alone, so it costs nothing on a large periodic structure, where RDKit's
    sanitization (ring perception on a graph with no ends) may not finish (2026-12-09: a nanotube froze the window)."""
    from collections import Counter
    n = Counter(SYMBOL[int(z)] for z in elements)
    order = (["C", "H"] if "C" in n else []) + sorted(k for k in n if not ("C" in n and k in ("C", "H")))
    out = "".join(f"{k}{n[k] if n[k] > 1 else ''}" for k in order if n.get(k))
    q = int(sum(int(x) for x in formal_charges)) if formal_charges is not None else 0
    return out + ("" if q == 0 else ("+" if q > 0 else "-") + (str(abs(q)) if abs(q) > 1 else ""))
