"""What every DFT code's bundle needs, whichever code the cluster has (ADR-0045): the structure as ASE atoms, a
k-point mesh from a spacing, the lattice compared with a reference, binding energies, and frames with DFT energies
and forces written for a MACE fine-tune.

Units: Å, eV, eV/Å; spacings in Å⁻¹ with the 2π included (|b_i| = 2π/d_i), as VASP's KSPACING.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..model.system import System

KSPACING = 0.25          # Å⁻¹, 2π included (ADR-0045 §2)
GAMMA_ONLY_ABOVE = 20.0  # Å: a cell edge this long or longer gets one k-point along it


def to_atoms(s: System):
    """ASE atoms of a MolForge system: symbols, positions, the cell and its periodicity (no charges or topology: DFT
    needs neither)."""
    from ase import Atoms
    if s.cell is None:
        return Atoms(symbols=s.symbols(), positions=np.asarray(s.positions, float), pbc=False)
    return Atoms(symbols=s.symbols(), positions=np.asarray(s.positions, float),
                 cell=np.asarray(s.cell.matrix, float), pbc=tuple(bool(p) for p in s.cell.pbc))


def kpoint_mesh(cell: np.ndarray, spacing: float = KSPACING, gamma_only_above: float = GAMMA_ONLY_ABOVE,
                pbc=(True, True, True)) -> tuple[int, int, int]:
    """Monkhorst–Pack divisions: ceil(|b_i| / spacing) along each periodic direction, at least 1; one along a
    non-periodic direction (a slab's vacuum) or an edge at least ``gamma_only_above`` long."""
    if spacing <= 0:
        raise ValueError(f"k-point spacing {spacing}: must be positive")
    m = np.asarray(cell, float)
    recip = 2 * math.pi * np.linalg.inv(m).T            # rows b_i, with a_i · b_j = 2π δ_ij
    out = []
    for i in range(3):
        edge = float(np.linalg.norm(m[i]))
        if not pbc[i] or edge >= gamma_only_above:
            out.append(1)
        else:
            out.append(max(1, math.ceil(float(np.linalg.norm(recip[i])) / spacing - 1e-9)))
    return tuple(out)


def lattice_parameters(cell: np.ndarray) -> dict[str, float]:
    """a, b, c (Å), α, β, γ (degrees) and the volume (Å³) of a cell given by its edge vectors as rows."""
    m = np.asarray(cell, float)
    a, b, c = (float(np.linalg.norm(v)) for v in m)

    def ang(u, v):
        return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v))))))
    return {"a": a, "b": b, "c": c, "alpha": ang(m[1], m[2]), "beta": ang(m[0], m[2]), "gamma": ang(m[0], m[1]),
            "volume": float(abs(np.linalg.det(m)))}


def compare_lattices(cell: np.ndarray, reference: np.ndarray) -> dict[str, dict[str, float]]:
    """Each lattice parameter beside the reference's, with the difference: per cent for lengths and the volume,
    degrees for angles."""
    got, ref = lattice_parameters(cell), lattice_parameters(reference)
    out = {}
    for k in got:
        if k in ("alpha", "beta", "gamma"):
            out[k] = {"value": got[k], "reference": ref[k], "diff_deg": got[k] - ref[k]}
        else:
            out[k] = {"value": got[k], "reference": ref[k], "diff_pct": 100 * (got[k] - ref[k]) / ref[k]}
    return out


@dataclass
class Binding:
    complex_eV: float
    slab_eV: float
    molecule_eV: float

    @property
    def energy_eV(self) -> float:
        """E_bind = E(slab + molecule) − E(slab) − E(molecule): negative when the molecule binds."""
        return self.complex_eV - self.slab_eV - self.molecule_eV

    @property
    def energy_kcal(self) -> float:
        return self.energy_eV * 23.060548


def write_training_frames(frames, path: Path) -> int:
    """Frames (ASE atoms with a calculator carrying energy and forces, as the code's reader returns them) as extended
    XYZ with ``REF_energy`` and ``REF_forces``, the keys MolForge's MACE fine-tune reads (ADR-0027). Returns the
    number written."""
    from ase.io import write
    out = []
    for at in frames:
        e, f = at.get_potential_energy(), at.get_forces()
        a = at.copy()
        a.calc = None
        a.info["REF_energy"] = float(e)
        a.arrays["REF_forces"] = np.asarray(f, float)
        out.append(a)
    write(str(path), out, format="extxyz")
    return len(out)


def frames_from_dump(dump: Path, data_file: Path, every: int = 1, max_frames: int | None = None,
                     start: int = 0) -> list:
    """ASE atoms of frames of a LAMMPS dump, every ``every``-th from ``start``, at most ``max_frames``. The elements
    come from the run's data file, matched by atom id (dump ``id`` column; ids 1..N as MolForge writes them)."""
    from ase import Atoms

    from ..io.lammps_data import read_data
    from ..io.lammps_dump import DumpReader
    s = read_data(data_file)
    sym = np.array(s.symbols())
    rd = DumpReader(dump)
    idx = list(range(start, len(rd), max(1, every)))
    if max_frames:
        idx = idx[:max_frames]
    out = []
    for i in idx:
        fr = rd.frame(i)
        if fr.n_atoms != len(sym):
            raise ValueError(f"frame {i} of {Path(dump).name} has {fr.n_atoms} atoms, the data file {len(sym)}")
        if "id" not in fr.data:
            raise ValueError(f"{Path(dump).name} has no id column: its atoms cannot be matched to elements")
        order = np.argsort(fr.data["id"])
        ids = np.asarray(fr.data["id"], int)[order]
        if not np.array_equal(ids, np.arange(1, len(sym) + 1)):
            raise ValueError(f"frame {i}: atom ids are not 1..{len(sym)}")
        pos = fr.positions()[order]
        at = Atoms(symbols=list(sym), positions=pos - fr.box[:, 0], cell=fr.cell_matrix(), pbc=True)
        at.wrap()
        at.info["timestep"] = int(fr.timestep)
        out.append(at)
    rd.close()
    return out
