"""Carbon nanostructures (ADR-0037, user 2026-12-09): graphene sheets, AB-stacked graphite and carbon nanotubes,
periodic (no edges), typed with GAFF2's aromatic carbon ``ca`` (charge 0; no π polarisation).

**Geometry:**
- **Graphene:** the rectangular four-atom cell (armchair along x, zigzag along y), ``Lx = 3 d``, ``Ly = √3 d`` for a
  C–C distance ``d`` (graphite's 1.42 Å by default), repeated ``nx`` × ``ny``; periodic in-plane.
- **Graphite:** ``layers`` sheets in Bernal (AB) stacking, ``spacing`` apart (3.35 Å), sheet B shifted by one bond
  along x; a bulk box (periodic along z when ``layers`` is even) or a slab with vacuum above.
- **Nanotubes:** ASE's ``nanotube`` (n, m) along z, periodic along the axis; multi-walled tubes are concentric
  tubes whose axial periods agree (armchair with armchair, zigzag with zigzag).

**Typing:** every carbon ``ca``, charge 0, bonds across the cell kept, terms from ``gaff2.dat`` through
``parametrize_typed`` (as the infinite cellulose chains). GAFF2 has no improper for a ``ca`` with three carbon
neighbours: parmchk2's ``ca-ca-ca-ca`` analog is used, labelled (user 2026-12-09; see ``type_carbon``), and the
graphite check (ADR-0037 §4) reports the sheets' flatness.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ..model.system import Cell, System

CC = 1.42                 # Å, graphite's C–C distance (a = 2.46 Å)
SPACING = 3.35            # Å, graphite's interlayer distance
MW_SPACING = 3.4          # Å, the wall spacing aimed at in a multi-walled tube
BOND_MAX = 1.75           # Å, bonded C–C within this (minimum image)
LABEL = "graphitic carbon, GAFF2 aromatic carbon (ca), charge 0, no π polarisation"


class CarbonError(ValueError):
    pass


def _bonds(s: System) -> None:
    """C–C bonds by distance with the minimum image (every carbon threefold in a perfect structure)."""
    x = s.positions
    n = len(x)
    pairs = []
    for i in range(n - 1):
        d = s.cell.minimum_image(x[i + 1:] - x[i])
        for j in np.flatnonzero(np.einsum("ij,ij->i", d, d) < BOND_MAX ** 2):
            pairs.append((i, i + 1 + int(j)))
    s.add_bonds(pairs, np.full(len(pairs), 1.5, np.float32))
    deg = np.bincount(np.array(pairs).ravel(), minlength=n) if pairs else np.zeros(n, int)
    if (deg != 3).any():
        raise CarbonError(f"{s.name}: {int((deg != 3).sum())} carbons are not threefold: the cell does not close the "
                          "structure (check the repeats)")


def _system(name: str, xyz: np.ndarray, cell: np.ndarray, meta: dict) -> System:
    s = System(name)
    s.add_atoms(np.full(len(xyz), 6), np.asarray(xyz, float))
    s.cell = Cell(np.asarray(cell, float))
    s.atoms["position"] = s.cell.to_cartesian(s.cell.to_fractional(s.positions) % 1.0)
    _bonds(s)
    s.meta["carbon"] = {**meta, "atoms": int(s.n_atoms), "label": LABEL}
    return s


def _sheet(nx: int, ny: int, d: float, z: float = 0.0, shift: float = 0.0) -> np.ndarray:
    h = math.sqrt(3.0) / 2.0 * d
    base = np.array([[0.0, 0.0], [d / 2, h], [1.5 * d, h], [2.0 * d, 0.0]])
    out = [base + [i * 3.0 * d + shift, j * 2.0 * h] for i in range(nx) for j in range(ny)]
    xy = np.vstack(out)
    return np.column_stack([xy, np.full(len(xy), z)])


def graphene(nx: int = 6, ny: int = 10, d: float = CC, vacuum: float = 20.0) -> System:
    """A graphene sheet periodic in x and y (``nx`` × ``ny`` rectangular cells, 4 atoms each), ``vacuum`` Å of box
    along z."""
    if nx < 1 or ny < 2:
        raise CarbonError("graphene needs nx >= 1 and ny >= 2 (a smaller cell bonds an atom to its own image)")
    lx, ly = nx * 3.0 * d, ny * math.sqrt(3.0) * d
    xyz = _sheet(nx, ny, d, z=vacuum / 2.0)
    return _system(f"graphene_{nx}x{ny}", xyz, np.diag([lx, ly, vacuum]),
                   {"kind": "graphene", "repeats": [nx, ny], "cc_A": d, "area_nm2": lx * ly / 100.0})


def graphite(nx: int = 6, ny: int = 10, layers: int = 4, d: float = CC, spacing: float = SPACING,
             vacuum: float | None = None) -> System:
    """AB-stacked graphite: ``layers`` sheets ``spacing`` apart. ``vacuum`` None: a bulk box periodic along z (an even
    number of layers, so the stacking closes); else a (001) slab with that much vacuum above."""
    if vacuum is None and layers % 2:
        raise CarbonError("bulk AB graphite needs an even number of layers (ABAB...) to be periodic along z")
    if nx < 1 or ny < 2:
        raise CarbonError("graphite needs nx >= 1 and ny >= 2")
    lx, ly = nx * 3.0 * d, ny * math.sqrt(3.0) * d
    z0 = 0.0 if vacuum is None else vacuum / 2.0
    xyz = np.vstack([_sheet(nx, ny, d, z=z0 + k * spacing, shift=d if k % 2 else 0.0) for k in range(layers)])
    lz = layers * spacing if vacuum is None else (layers - 1) * spacing + vacuum
    kind = "graphite" if vacuum is None else "graphite (001) slab"
    return _system(f"graphite_{nx}x{ny}x{layers}", xyz, np.diag([lx, ly, lz]),
                   {"kind": kind, "repeats": [nx, ny], "layers": layers, "cc_A": d, "spacing_A": spacing,
                    "area_nm2": lx * ly / 100.0, "thickness_A": (layers - 1) * spacing,
                    **({"vacuum_A": vacuum} if vacuum is not None else {})})


def tube_geometry(n: int, m: int, d: float = CC) -> dict:
    """Diameter, chiral angle and axial period of an (n, m) tube."""
    a = math.sqrt(3.0) * d
    dia = a * math.sqrt(n * n + n * m + m * m) / math.pi
    theta = math.degrees(math.atan2(math.sqrt(3.0) * m, 2 * n + m))
    g = math.gcd(2 * m + n, 2 * n + m)
    period = math.sqrt(3.0) * math.pi * dia / g
    kind = "armchair" if n == m else ("zigzag" if m == 0 else "chiral")
    return {"n": n, "m": m, "diameter_A": dia, "chiral_angle_deg": theta, "period_A": period, "kind": kind}


def nanotube(n: int, m: int = 0, cells: int = 4, d: float = CC, box: float | None = None) -> System:
    """A single-walled (n, m) tube along z, ``cells`` axial periods, periodic along the axis; a square cross-section
    ``box`` Å wide (default: the diameter + 20 Å)."""
    return multiwall([(n, m)], cells, d, box)


def multiwall(tubes: list[tuple[int, int]], cells: int = 4, d: float = CC, box: float | None = None) -> System:
    """Concentric tubes (innermost first), each periodic along z. Their axial periods must agree (armchair tubes with
    each other, zigzag tubes with each other); the wall spacings are reported."""
    from ase.build import nanotube as ase_tube
    if not tubes:
        raise CarbonError("no tube given")
    geo = [tube_geometry(n, m, d) for n, m in tubes]
    if any(t["n"] < 1 or t["m"] < 0 or t["m"] > t["n"] for t in geo):
        raise CarbonError("each tube needs n >= 1 and 0 <= m <= n")
    per = geo[0]["period_A"]
    if any(abs(t["period_A"] - per) > 1e-6 for t in geo):
        raise CarbonError("the tubes' axial periods differ ("
                          + ", ".join(f"({t['n']},{t['m']}) {t['period_A']:.3f} Å" for t in geo)
                          + "): use armchair tubes together or zigzag tubes together")
    dias = [t["diameter_A"] for t in geo]
    if any(b <= a for a, b in zip(dias, dias[1:])):
        raise CarbonError("list the tubes from the innermost out")
    width = box or (dias[-1] + 20.0)
    xyz = []
    for n, m in tubes:
        t = ase_tube(n, m, length=cells, bond=d)
        p = t.get_positions()
        p[:, :2] -= p[:, :2].mean(axis=0)
        xyz.append(p)
    xyz = np.vstack(xyz) + [width / 2.0, width / 2.0, 0.0]
    walls = [(b - a) / 2.0 for a, b in zip(dias, dias[1:])]
    name = "cnt_" + "_".join(f"{n}_{m}" for n, m in tubes)
    return _system(name, xyz, np.diag([width, width, cells * per]),
                   {"kind": "nanotube" if len(tubes) == 1 else "multi-walled nanotube", "tubes": geo,
                    "cells": cells, "length_A": cells * per, "cc_A": d, "wall_spacing_A": walls})


def armchair_mwcnt(n: int, walls: int, cells: int = 4, d: float = CC, box: float | None = None) -> System:
    """A multi-walled armchair tube from (n, n) outward, each wall (n + 5k, n + 5k): about 3.39 Å apart."""
    return multiwall([(n + 5 * k, n + 5 * k) for k in range(walls)], cells, d, box)


def report_text(s: System) -> str:
    """What was built, in lines: kind, atoms, cell, and the kind's own geometry."""
    m = s.meta["carbon"]
    L = s.cell.matrix
    out = [f"{s.name}: {m['kind']}, {m['atoms']} carbon atoms, box {L[0, 0]:.3f} × {L[1, 1]:.3f} × {L[2, 2]:.3f} Å, "
           f"C–C {m['cc_A']:.3f} Å"]
    if "area_nm2" in m:
        out.append(f"  in-plane area {m['area_nm2']:.3f} nm² ({m['repeats'][0]} × {m['repeats'][1]} rectangular cells)")
    if "layers" in m:
        out.append(f"  {m['layers']} sheets, AB stacked, {m['spacing_A']:.3f} Å apart"
                   + (f"; {m['thickness_A']:.2f} Å thick, {m['vacuum_A']:g} Å vacuum" if "vacuum_A" in m
                      else "; periodic along z (bulk)"))
    for t in m.get("tubes", []):
        out.append(f"  ({t['n']},{t['m']}) {t['kind']}: diameter {t['diameter_A']:.3f} Å, chiral angle "
                   f"{t['chiral_angle_deg']:.2f}°, axial period {t['period_A']:.3f} Å")
    if "length_A" in m:
        out.append(f"  {m['cells']} axial periods, {m['length_A']:.3f} Å, periodic along z (no ends)")
    if m.get("wall_spacing_A"):
        out.append("  wall spacings " + ", ".join(f"{w:.3f}" for w in m["wall_spacing_A"]) + " Å")
    out.append(f"  model: {m['label']}")
    return "\n".join(out)


IMPROPER_ANALOG = "improper ca-ca-ca-ca"     # user 2026-12-09: parmchk2's analog, labelled, as tleap would use it
# The Lennard-Jones of the carbons. GAFF2's ca (R* 1.8606 Å, σ 3.315 Å) squeezed graphite (spacing −1.99 %, density
# +4.27 % in the check of 2026-12-09); the user chose GAFF1's ca (gaff.dat, R* 1.9080 Å, σ 3.400 Å, ε 0.086 kcal/mol,
# the σ of Cheng and Steele's graphite) for the graphite surface, whose types are its own (``_gr``), the resin staying
# GAFF2. The structures this module builds keep GAFF2's unless asked: their label ``ca`` is GAFF2's in a mixed box.
LJ_CHOICES = {"gaff2": "GAFF2's ca", "gaff": "GAFF1's ca (gaff.dat)"}
SURFACE_LJ = "gaff"


def type_carbon(s: System, workdir: str | Path | None = None, lj: str = "gaff2"):
    """Type ``s`` (from this module) with GAFF2: every carbon ``ca``, charge 0. Returns parametrize_typed's result.
    ``lj`` "gaff": the carbons' Lennard-Jones is GAFF1's ``ca`` (``SURFACE_LJ``, the graphite surface), recorded.

    GAFF2 has no improper for a ``ca`` with three ``ca`` neighbours; parmchk2 gives ``ca-ca-ca-ca`` 1.1 kcal/mol, 180°,
    n = 2 ("same as c2-ca-ca-ca", penalty 31.1), the value of GAFF2's own aromatic improper. The user accepted it for
    all-carbon structures (2026-12-09): it is used and labelled as an analog. Any other analog term is still an error."""
    import tempfile

    from ..ff.gaff import parametrize_typed, run_parmchk2, write_typed_mol2
    if set(np.asarray(s.atoms["element"]).tolist()) != {6}:
        raise CarbonError("only all-carbon structures are typed here (edges and groups need their own charges)")
    s.set_column("charge", np.zeros(s.n_atoms))
    # every carbon has the same chemistry: parmchk2 once, on 16 atoms of graphite (it takes minutes on thousands)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_carbon_"))
    ref = wd / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    piece = graphite(2, 2, 2)
    piece.set_column("charge", np.zeros(piece.n_atoms))
    write_typed_mol2(piece, ["ca"] * piece.n_atoms, ref / "typed.mol2")
    fm = run_parmchk2(ref, "gaff2")
    r = parametrize_typed(s, ["ca"] * s.n_atoms, workdir=wd, allow_analogs=True, frcmod=fm)
    other = [t for t in r.analog_terms if t != IMPROPER_ANALOG]
    if other:
        raise CarbonError(f"{s.name}: analog terms other than the accepted {IMPROPER_ANALOG}: {other}")
    if lj not in LJ_CHOICES:
        raise CarbonError(f"lj: {lj!r} is not one of {sorted(LJ_CHOICES)}")
    label = LABEL
    if lj != "gaff2":
        _use_lj(s, lj)
        label = LABEL.replace("GAFF2 aromatic carbon (ca)", f"GAFF2 aromatic carbon (ca) with {LJ_CHOICES[lj]} "
                                                             "Lennard-Jones")
    s.meta["charges"] = {"method": "zero (graphitic carbon, GAFF2 ca)", "note": label}
    s.meta["forcefield"] = {**s.meta.get("forcefield", {}), "name": "GAFF2 (graphitic carbon)", "label": label,
                            "analogs": list(r.analog_terms), "lj": lj}
    return r


def _use_lj(s: System, version: str, labels: set[str] | None = None) -> None:
    """Every carbon's Lennard-Jones from ``version``'s parameter file (its ``ca`` line, with its provenance);
    ``labels``: only the atom types named (an oxidised sheet's ``ca``, not its groups)."""
    from ..ff.amber import parse_dat
    from ..ff.gaff import GAFF_CITATION
    from ..model.system import Provenance
    from ..tools import gaff_file
    ap = parse_dat(gaff_file(version))
    term = ap.nonbonded.get("ca")
    if term is None:
        raise CarbonError(f"{version}.dat has no ca Lennard-Jones")
    rstar, eps = term.values
    for row in s.types["atom"].rows:
        if labels is not None and row.label not in labels:
            continue
        row.params = (eps, 2.0 * rstar / 2 ** (1 / 6))
        row.provenance = Provenance(ap.source_label, term.line, ap.sha256, GAFF_CITATION, False,
                                    f"{LJ_CHOICES[version]} Lennard-Jones, user 2026-12-09 (ADR-0037)")


# --------------------------------------------------------------------------- the check (ADR-0037 §4)
# The crystal the check is measured against: hexagonal AB graphite, a = 2.464 Å, c = 6.711 Å (Trucano and Chen,
# Nature 258 (1975) 136-137; the cell of tests/fixtures/crystals/graphite.cif). Interlayer spacing c/2; density from
# 4 atoms in the hexagonal cell.
GRAPHITE_REF = {"a_A": 2.464, "c_A": 6.711, "source": "Trucano and Chen, Nature 258 (1975) 136-137 (X-ray, 298 K)"}
GRAPHITE_REF["spacing_A"] = GRAPHITE_REF["c_A"] / 2.0
GRAPHITE_REF["density_g_cm3"] = (4 * 12.011 / (math.sqrt(3.0) / 2.0 * GRAPHITE_REF["a_A"] ** 2 * GRAPHITE_REF["c_A"]
                                               * 0.602214076))
CHECK_TOL = 0.02                     # spacing and density within 2 % (ADR-0037 §4, as the cellulose gate)
CHECK_REPS = (8, 14, 6)              # 2688 atoms; an even number of sheets closes the AB stacking along z
TUBE_CHECK = (10, 10, 10)            # (n, m, axial periods): 400 atoms


def _block_se(x, blocks: int = 10) -> float:
    m = np.array([b.mean() for b in np.array_split(np.asarray(x, float), blocks)])
    return float(m.std(ddof=1) / np.sqrt(len(m)))


def _check_styles() -> list[str]:
    """No charges in the model, so no Coulomb and no k-space: the pair is Lennard-Jones alone."""
    return ["units           real", "atom_style      full", "bond_style      harmonic", "angle_style     harmonic",
            "dihedral_style  fourier", "improper_style  cvff", "pair_style      lj/cut 10.0",
            "pair_modify     mix arithmetic tail yes", "special_bonds   amber"]


def check_input(kind: str, T: float = 298.15, equil_ps: float = 200.0, avg_ps: float = 1000.0,
                seed: int = 4928462) -> str:
    """``kind`` "graphite": NPT with x, y and z free and independent (the box is orthogonal), the box lengths and
    density averaged. "tube": NPT along the axis only (its box across stays as built), then the end structure."""
    ne, na = int(equil_ps * 1000), int(avg_ps * 1000)
    styles = _check_styles()
    if kind == "tube":                                   # vacuum across: no tail correction, z periodic only for p
        styles[-2] = "pair_modify     mix arithmetic"
        baro = f"fix             int all npt temp {T!r} {T!r} 100.0 z 1.0 1.0 1000.0"
    else:
        baro = f"fix             int all npt temp {T!r} {T!r} 100.0 aniso 1.0 1.0 1000.0 couple none"
    return "\n".join([
        f"# MolForge: carbon check (ADR-0037 §4), {kind}", *styles, "read_data       data.in",
        "include         ff.params", "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
        "thermo_style    custom step temp press pe density lx ly lz", "thermo          1000",
        "min_style       cg", "minimize        1e-8 1e-10 5000 50000", "reset_timestep  0",
        f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian", "timestep        1.0", baro,
        f"run             {ne}", "reset_timestep  0", "variable        bx equal lx", "variable        by equal ly",
        "variable        bz equal lz", "variable        rho equal density",
        "fix             box all ave/time 10 100 1000 v_bx v_by v_bz v_rho file box.dat",
        f"run             {na}", "write_data      end.data", ""])


def _bond_stats(s: System) -> dict:
    b = np.asarray(s.topology["bonds"]["atoms"]).reshape(-1, 2)
    d = np.linalg.norm(s.cell.minimum_image(s.positions[b[:, 1]] - s.positions[b[:, 0]]), axis=1)
    return {"mean_A": float(d.mean()), "max_A": float(d.max()), "broken": int((d > BOND_MAX).sum())}


def graphite_result(folder, s0: System, reps=CHECK_REPS) -> dict:
    """The graphite check's numbers and verdict from a finished run (``box.dat``, ``end.data``): the in-plane cell
    (from x and from y, which a rectangular cell measures separately), the interlayer spacing and the density against
    ``GRAPHITE_REF``; each sheet's out-of-plane spread at the end; the C–C bonds."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    d = np.loadtxt(folder / "box.dat", comments="#", ndmin=2)
    nx, ny, nl = reps
    a_x = d[:, 1] / (nx * math.sqrt(3.0))                # Lx = nx · 3d = nx · √3 a
    a_y = d[:, 2] / ny                                   # Ly = ny · √3 d = ny · a
    sp = d[:, 3] / nl
    got = {"a_from_x_A": [float(a_x.mean()), _block_se(a_x)], "a_from_y_A": [float(a_y.mean()), _block_se(a_y)],
           "spacing_A": [float(sp.mean()), _block_se(sp)], "density_g_cm3": [float(d[:, 4].mean()), _block_se(d[:, 4])]}
    ref = GRAPHITE_REF
    dev = {"a_from_x_A": got["a_from_x_A"][0] / ref["a_A"] - 1, "a_from_y_A": got["a_from_y_A"][0] / ref["a_A"] - 1,
           "spacing_A": got["spacing_A"][0] / ref["spacing_A"] - 1,
           "density_g_cm3": got["density_g_cm3"][0] / ref["density_g_cm3"] - 1}
    out = {"measured": got, "reference": ref, "relative_deviation": dev, "samples": int(len(d))}
    end = folder / "end.data"
    if end.exists():
        s1 = read_data(end)
        z0 = s0.positions[:, 2]
        sheet = np.round((z0 - z0.min()) / SPACING).astype(int) % nl
        spreads = []
        for k in range(nl):
            idx = np.flatnonzero(sheet == k)
            z = s1.positions[idx, 2]
            lz = s1.cell.matrix[2, 2]
            z = z - lz * np.round((z - z[0]) / lz)        # one sheet whole across the periodic boundary
            spreads.append(float(np.sqrt(np.mean((z - z.mean()) ** 2))))
        out["flatness"] = {"rms_A": spreads, "max_rms_A": max(spreads)}
        s1.topology["bonds"] = s0.topology["bonds"]
        out["bonds"] = _bond_stats(s1)
    fails = [f"{k.split('_')[0]} {100 * dev[k]:+.2f} %" for k in ("spacing_A", "density_g_cm3")
             if abs(dev[k]) > CHECK_TOL]
    if out.get("bonds", {}).get("broken"):
        fails.append(f"{out['bonds']['broken']} bonds stretched past {BOND_MAX} Å")
    out["passed"] = not fails and "flatness" in out
    out["text"] = (("passed: " if out["passed"] else "failed: " + "; ".join(fails or ["no end structure"]) + "; ")
                   + f"spacing {got['spacing_A'][0]:.3f} ± {got['spacing_A'][1]:.3f} Å ({100 * dev['spacing_A']:+.2f} %),"
                   f" density {got['density_g_cm3'][0]:.4f} g/cm³ ({100 * dev['density_g_cm3']:+.2f} %), a "
                   f"{got['a_from_x_A'][0]:.4f} / {got['a_from_y_A'][0]:.4f} Å from x / y "
                   f"({100 * dev['a_from_x_A']:+.2f} / {100 * dev['a_from_y_A']:+.2f} %, reported)"
                   + (f"; sheets' out-of-plane spread at most {out['flatness']['max_rms_A']:.3f} Å rms"
                      if "flatness" in out else ""))
    return out


def tube_result(folder, s0: System) -> dict:
    """The tube check from a finished run: its mean diameter at the end against the ideal (n, m) diameter at
    graphite's 1.42 Å, how round it stayed (the spread of the atoms' radii), the axial period, and the C–C bonds."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    s1 = read_data(folder / "end.data")
    geo = s0.meta["carbon"]["tubes"][0]
    xy = s1.positions[:, :2]
    r = np.linalg.norm(xy - xy.mean(axis=0), axis=1)
    d = np.loadtxt(folder / "box.dat", comments="#", ndmin=2)
    period = d[:, 3] / s0.meta["carbon"]["cells"]
    s1.topology["bonds"] = s0.topology["bonds"]
    out = {"diameter_A": float(2 * r.mean()), "ideal_diameter_A": geo["diameter_A"],
           "relative_deviation": float(2 * r.mean() / geo["diameter_A"] - 1), "radius_spread_A": float(r.std()),
           "period_A": [float(period.mean()), _block_se(period)], "ideal_period_A": geo["period_A"],
           "bonds": _bond_stats(s1), "tube": [geo["n"], geo["m"]]}
    out["passed"] = out["bonds"]["broken"] == 0
    out["text"] = (("passed: no bond broken; " if out["passed"] else f"failed: {out['bonds']['broken']} bonds broken; ")
                   + f"({geo['n']},{geo['m']}) diameter {out['diameter_A']:.3f} Å against {geo['diameter_A']:.3f} Å "
                   f"ideal ({100 * out['relative_deviation']:+.2f} %), radii spread {out['radius_spread_A']:.3f} Å, "
                   f"axial period {out['period_A'][0]:.4f} Å against {geo['period_A']:.4f} Å")
    return out


def carbon_check(workdir, T: float = 298.15, equil_ps: float = 200.0, avg_ps: float = 1000.0, threads: int = 8,
                 accel: str = "omp", log=None, lj: str = SURFACE_LJ) -> dict:
    """Run the graphite check and the tube check here (ADR-0037 §4) and write ``carbon_check.json`` in ``workdir``.
    ``lj``: the carbons' Lennard-Jones (``type_carbon``), recorded; the graphite surface accepts only its own."""
    import datetime
    import json

    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    say = log or (lambda m: None)
    wd = Path(workdir)
    out = {"T_K": T, "equil_ps": equil_ps, "avg_ps": avg_ps, "date": datetime.date.today().isoformat(),
           "model": LABEL, "lj": lj, "lj_text": LJ_CHOICES.get(lj, lj), "improper": IMPROPER_ANALOG + " (parmchk2 analog, accepted 2026-12-09)"}
    for kind, s in (("graphite", graphite(*CHECK_REPS)), ("tube", nanotube(TUBE_CHECK[0], TUBE_CHECK[1],
                                                                             TUBE_CHECK[2]))):
        d = wd / kind
        d.mkdir(parents=True, exist_ok=True)
        type_carbon(s, workdir=d / "typing", lj=lj)
        write_data(s, d / "data.in")
        write_params(s, d / "ff.params")
        (d / "in.check").write_text(check_input(kind, T, equil_ps, avg_ps), encoding="utf-8", newline="\n")
        say(f"{kind}: {s.n_atoms} atoms, {equil_ps:g} + {avg_ps:g} ps at {T:g} K ({accel}, {threads} threads)")
        r = engine.run(d, "in.check", accel=accel, threads=threads)
        if r.returncode != 0 or r.errors:
            raise CarbonError(f"the {kind} check's LAMMPS run failed: {r.errors[:3]}")
        out[kind] = graphite_result(d, s) if kind == "graphite" else tube_result(d, s)
        out[kind]["atoms"] = s.n_atoms
        say(f"{kind} check {out[kind]['text']}")
    out["passed"] = out["graphite"]["passed"] and out["tube"]["passed"]
    (wd / "carbon_check.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out
