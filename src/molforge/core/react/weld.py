"""Welding of two slabs (ADR-0025; user decisions 2026-11-25).

Each slab is cured on its own between repulsive z walls (``network.slab`` + ``CureSettings(walls=True)``), so no bond
is cut and both of its faces are free surfaces. ``stack`` joins two cured slabs into one box, periodic in all three
directions:

    z = 0 ........ gap/2 | slab A | gap | slab B | gap/2 ........ z = Lz  (≡ 0)

so there are two interfaces: A's top against B's bottom, and B's top against A's bottom through the periodic boundary.
Slab A's atoms keep ids 1..n_A, slab B's are n_A+1..N, and ``meta["weld"]`` records n_A: every later dump is split
into the two slabs by atom id (exchange reactions do not renumber atoms).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..model.system import Cell, System

GAP = 3.0           # Å between the slabs when they are stacked (the equilibration's barostat closes it)
GROUPS_FILE = "weld.groups"   # beside each replica's data file: slab A's atom count, read by the weld hold
LATERAL_TOL = 1e-3  # Å: the two slabs must have the same in-plane cell


class WeldError(ValueError):
    pass


def _lateral(s: System) -> tuple[float, float]:
    m = np.asarray(s.cell.matrix, float)
    if abs(m[1, 0]) > 1e-9 or abs(m[2, 0]) > 1e-9 or abs(m[2, 1]) > 1e-9:
        raise WeldError(f"{s.name}: a weld needs orthorhombic slabs (its cell is tilted)")
    return float(m[0, 0]), float(m[1, 1])


def stack(a: System, b: System, ff=None, gap: float = GAP, name: str = "weld") -> System:
    """Slab A below slab B in a box periodic along x, y and z, ``gap`` Å apart at both interfaces. ``ff``: the
    network's type set (``NetworkFF``); the stack is retyped with it so both slabs share one numbering."""
    if a.cell is None or b.cell is None:
        raise WeldError("both slabs need their cell")
    la, lb = _lateral(a), _lateral(b)
    if max(abs(la[0] - lb[0]), abs(la[1] - lb[1])) > LATERAL_TOL:
        raise WeldError(f"the slabs have different in-plane cells ({la[0]:.3f} x {la[1]:.3f} and {lb[0]:.3f} x "
                        f"{lb[1]:.3f} Å): pack both with the same lateral edge")
    if gap <= 0:
        raise WeldError("the gap between the slabs must be positive")
    za, zb = a.positions[:, 2], b.positions[:, 2]
    dz_a = gap / 2 - float(za.min())
    top_a = float(za.max()) + dz_a
    dz_b = top_a + gap - float(zb.min())
    lz = float(zb.max()) + dz_b + gap / 2
    out = System(name)
    out.replicate_molecule(a, [a.positions + np.array([0.0, 0.0, dz_a])])
    out.replicate_molecule(b, [b.positions + np.array([0.0, 0.0, dz_b])])
    out.atoms["mol"] = out.molecule_ids()
    if "unit" in a.atoms and "unit" in b.atoms:       # slab B's precursors numbered after slab A's
        ua, ub = np.asarray(a.atoms["unit"], np.int64), np.asarray(b.atoms["unit"], np.int64)
        out.atoms["unit"] = np.concatenate([ua, ub + int(ua.max(initial=0))])
    elif "unit" in out.atoms:
        del out.atoms["unit"]
    out.cell = Cell.orthorhombic(la[0], la[1], lz)          # periodic in x, y and z (Cell's default)
    out.meta.update({k: v for k, v in a.meta.items() if k in ("styles", "styles_source", "forcefield", "charges",
                                                              "units")})
    if ff is not None:
        ff.retype(out)
    if abs(out.net_charge() - a.net_charge() - b.net_charge()) > 1e-6:
        raise WeldError("the stack's net charge is not the sum of the slabs'")
    out.meta["weld"] = {
        "n_a": int(a.n_atoms), "n_b": int(b.n_atoms), "gap": gap, "lz": lz,
        # the two interfaces as fractions of the box height at the start (the analysis finds them in every frame)
        "interfaces": [round((top_a + gap / 2) / lz, 6), 0.0],
        "slabs": [{"name": x.name, "atoms": int(x.n_atoms), "thickness": float(np.ptp(x.positions[:, 2])),
                   "conversion": (x.meta.get("crosslink") or {}).get("conversion"),
                   "seeds": (x.meta.get("mixture") or {}).get("seed")} for x in (a, b)],
    }
    return out


def groups_text(weld_meta: dict) -> str:
    """The include file the weld hold reads (``GROUPS_FILE``): slab A's atom count of this replica's stack. Counts
    can differ between replicas (a condensation cure removes its byproduct), so it travels with the data file, not in
    the script."""
    return (f"# MolForge weld stack (ADR-0025): slab A is atom ids 1..{int(weld_meta['n_a'])}, slab B the other "
            f"{int(weld_meta['n_b'])}\nvariable        weld_n_a equal {int(weld_meta['n_a'])}\n")


def write_groups(weld_meta: dict, folder) -> Path:
    f = Path(folder) / GROUPS_FILE
    f.write_text(groups_text(weld_meta), encoding="utf-8", newline="\n")
    return f


def read_groups(path) -> int:
    import re
    m = re.search(r"^variable\s+weld_n_a\s+equal\s+(\d+)", Path(path).read_text(encoding="utf-8"), re.M)
    if m is None:
        raise WeldError(f"{path}: no 'variable weld_n_a equal N'")
    return int(m.group(1))


def slab_of(atom_ids: np.ndarray, n_a: int) -> np.ndarray:
    """0 for slab A, 1 for slab B, from LAMMPS atom ids (1-based)."""
    return (np.asarray(atom_ids) > int(n_a)).astype(int)


def crossing_bonds(bond_atoms: np.ndarray, n_a: int) -> int:
    """Bonds with one atom in each slab (``bond_atoms``: (n, 2) LAMMPS atom ids)."""
    b = np.asarray(bond_atoms).reshape(-1, 2)
    s = slab_of(b, n_a)
    return int(np.count_nonzero(s[:, 0] != s[:, 1]))
