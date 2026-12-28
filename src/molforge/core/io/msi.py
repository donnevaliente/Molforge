"""MSI/Materials Studio ``.car`` (coordinates, atom types, charges) and ``.mdf`` (connections) files: the input format
of msi2lmp, and how force-field-typed structures come from Materials Studio (ADR-0022 step 3).

Read: one System per file pair, with the atom types in the ``gaff_type`` column (the per-atom type column's
historical name), the charges of the ``.car`` file, the bonds of the ``.mdf`` file and the periodic cell when the file
has one. Written: the same, from a typed System, for msi2lmp. Connections that cross the periodic boundary (``%``) and
bond orders after ``/`` are read; symmetry operations other than P1 are not supported (msi2lmp's own limitation).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..model.elements import SYMBOL, Z_OF
from ..model.system import Cell, System


class MsiError(ValueError):
    pass


def cell_from_parameters(a: float, b: float, c: float, alpha: float, beta: float, gamma: float) -> Cell:
    """The cell of a ``.car`` file's ``PBC a b c alpha beta gamma`` line, as msi2lmp builds it (``ReadCarFile.c``):
    a along x, b in the xy plane (LAMMPS's restricted triclinic form), the coordinates of the file unchanged."""
    ca, cb, cg, sg = (np.cos(np.radians(alpha)), np.cos(np.radians(beta)), np.cos(np.radians(gamma)),
                      np.sin(np.radians(gamma)))
    xy, xz = b * cg, c * cb
    yz = c * (ca - cg * cb) / sg if abs(sg) > 1e-4 else 0.0
    ly, lz = np.sqrt(b * b - xy * xy), np.sqrt(c * c - xz * xz - yz * yz)
    if abs(alpha - 90) < 1e-6 and abs(beta - 90) < 1e-6 and abs(gamma - 90) < 1e-6:
        return Cell.orthorhombic(a, b, c)
    return Cell(np.array([[a, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]], float))


def cell_parameters(cell: Cell) -> tuple[float, float, float, float, float, float]:
    """``a b c alpha beta gamma`` (Å, degrees) of a cell."""
    m = np.asarray(cell.matrix, float)
    a, b, c = (float(np.linalg.norm(v)) for v in m)

    def ang(u, v):
        return float(np.degrees(np.arccos(np.clip(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))
    return a, b, c, ang(m[1], m[2]), ang(m[0], m[2]), ang(m[0], m[1])


def read_car_mdf(car: str | Path, mdf: str | Path | None = None, name: str | None = None) -> System:
    car = Path(car)
    mdf = Path(mdf) if mdf else car.with_suffix(".mdf")
    lines = car.read_text(encoding="latin-1").splitlines()
    pbc = any(ln.strip().upper() == "PBC=ON" for ln in lines[:4])
    cell = None
    atoms = []
    k = 0
    while k < len(lines) and not lines[k].startswith("!DATE"):
        k += 1
    k += 1
    if pbc and k < len(lines) and lines[k].startswith("PBC"):
        a, b, c, al, be, ga = (float(x) for x in lines[k].split()[1:7])
        group = lines[k].split()[7:8]
        if group and group[0] not in ("(P1)", "P1"):
            raise MsiError(f"{car.name}: space group {group[0]}: only P1 cells are read (as msi2lmp)")
        cell = cell_from_parameters(a, b, c, al, be, ga)
        k += 1
    mol = 1
    for ln in lines[k:]:
        w = ln.split()
        if not w:
            continue
        if w[0] == "end":
            mol += 1
            continue
        if len(w) < 9:
            continue
        atoms.append({"name": w[0], "xyz": (float(w[1]), float(w[2]), float(w[3])), "res": w[4], "resnum": w[5],
                      "type": w[6], "element": w[7], "charge": float(w[8]), "mol": mol})
    s = System(name or car.stem)
    z = [Z_OF[a["element"]] for a in atoms]
    s.add_atoms(z, np.array([a["xyz"] for a in atoms], float), charge=np.array([a["charge"] for a in atoms]))
    s.set_column("gaff_type", np.array([a["type"] for a in atoms], dtype=object))
    if cell is not None:
        s.cell = cell
        # .car coordinates may sit anywhere relative to the cell: keep them, the cell is periodic
    # the .mdf lists the same atoms in the same order as the .car (msi2lmp's assumption); its names are
    # "<residue>_<n>:<atom>", unique within an @molecule block, and its residue numbers need not be the .car's
    rows, mol_no = [], 0
    for ln in mdf.read_text(encoding="latin-1").splitlines():
        if ln.startswith("@molecule"):
            mol_no += 1
            continue
        if ":" not in ln or ln.startswith(("@", "!", "#")):
            continue
        w = ln.split()
        if len(w) >= 12:
            rows.append((mol_no, w[0], w[12:]))
    if len(rows) != len(atoms):
        raise MsiError(f"{mdf.name} lists {len(rows)} atoms, {car.name} {len(atoms)}")
    index = {(m, key): i for i, (m, key, _) in enumerate(rows)}
    bonds = set()
    for i, (m, me, conns) in enumerate(rows):
        res = me.split(":")[0]
        for c in conns:
            c = c.split("/")[0].split("%")[0]
            key = c if ":" in c else f"{res}:{c}"
            j = index.get((m, key))
            if j is None:
                raise MsiError(f"{mdf.name}: {me} is connected to an unknown atom {c}")
            if i != j:
                bonds.add((min(i, j), max(i, j)))
    if bonds:
        s.add_bonds(sorted(bonds))
    return s


def write_car_mdf(s: System, base: str | Path, molecule: str = "molforge") -> tuple[Path, Path]:
    """``base.car`` and ``base.mdf`` of a typed System (types from ``gaff_type``, charges as they are)."""
    base = Path(base)
    t = [str(x) for x in s.atoms["gaff_type"]]
    el = [SYMBOL[int(z)] for z in s.atoms["element"]]
    names = [f"{e}{i + 1}" for i, e in enumerate(el)]
    q = np.asarray(s.atoms["charge"], float)
    xyz = np.asarray(s.positions, float)
    car = ["!BIOSYM archive 3", "PBC=ON" if s.cell is not None else "PBC=OFF", "MolForge generated CAR file",
           "!DATE written by MolForge"]
    if s.cell is not None:
        m = np.asarray(s.cell.matrix, float)
        if not np.allclose([m[0, 1], m[0, 2], m[1, 2]], 0.0):
            raise MsiError("the cell must be in restricted triclinic form (a along x, b in the xy plane)")
        a, b, c, al, be, ga = cell_parameters(s.cell)
        car.append(f"PBC {a:12.6f} {b:12.6f} {c:12.6f} {al:12.6f} {be:12.6f} {ga:12.6f} (P1)")
    for i in range(s.n_atoms):
        car.append(f"{names[i]:<5} {xyz[i, 0]:14.9f} {xyz[i, 1]:14.9f} {xyz[i, 2]:14.9f} XXXX 1      "
                   f"{t[i]:<7} {el[i]:<2} {q[i]:7.4f}")
    car += ["end", "end"]
    nb = s.neighbors()
    mdf = ["!BIOSYM molecular_data 4", " ", "!Date: written by MolForge", " ", "#topology", "",
           "@column 1 element", "@column 2 atom_type", "@column 3 charge_group", "@column 4 isotope",
           "@column 5 formal_charge", "@column 6 charge", "@column 7 switching_atom", "@column 8 oop_flag",
           "@column 9 chirality_flag", "@column 10 occupancy", "@column 11 xray_temp_factor", "@column 12 connections",
           " ", f"@molecule {molecule}", " "]
    for i in range(s.n_atoms):
        conn = " ".join(names[j] for j in sorted(nb[i]))
        mdf.append(f"XXXX_1:{names[i]:<12} {el[i]:<2} {t[i]:<6} 1     0  0 {q[i]:10.4f} 0 0 8 1.0000  0.0000 {conn}")
    mdf += [" ", "!", "#end"]
    cp, mp = base.with_suffix(".car"), base.with_suffix(".mdf")
    # msi2lmp seeks in its input: CRLF line ends on Windows (text-mode positions are wrong on LF-only files)
    nl = "\r\n"
    cp.write_text(nl.join(car) + nl, encoding="latin-1", newline="")
    mp.write_text(nl.join(mdf) + nl, encoding="latin-1", newline="")
    return cp, mp
