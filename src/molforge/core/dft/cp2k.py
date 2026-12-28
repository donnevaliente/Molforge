"""CP2K inputs and outputs (ADR-0045): Quickstep GPW, PBE with D3(BJ) by default, the cluster's own basis and
pseudopotential files (BASIS_MOLOPT, GTH_POTENTIALS, dftd3.dat in CP2K's data folder).

Tasks: ``energy`` (ENERGY_FORCE, with the stress), ``relax`` (GEO_OPT, positions only), ``cell`` (CELL_OPT,
positions and cell) and ``charges`` (ADR-0046: atomic charges fitted to the periodic electrostatic potential by
CP2K's RESP module with the REPEAT functional of Campañá, Mussard and Woo, J. Chem. Theory Comput. 2009, 5, 2866;
the potential from GPW as in Golze, Hutter and Iannuzzi, Phys. Chem. Chem. Phys. 2015, 17, 14307). A mesh of one k-point runs at Γ with OT; a larger mesh uses k-points with diagonalisation and
Broyden mixing (OT works at Γ only).

The output is read for the total energy, the forces, the stress, the SCF and optimisation convergence and the CP2K
version, in both the older layout and the ``FORCES|`` / ``STRESS|`` layout of CP2K 2023 and later.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import common

HARTREE_EV = 27.211386245988
HA_BOHR_EV_A = 51.42208619083232
TASKS = {"energy": "ENERGY_FORCE", "relax": "GEO_OPT", "cell": "CELL_OPT", "charges": "ENERGY"}
PROJECT = "mf"


@dataclass
class Settings:
    functional: str = "PBE"
    d3: bool = True                       # DFT-D3 with Becke–Johnson damping
    cutoff_ry: float = 400.0
    rel_cutoff_ry: float = 50.0
    basis: str = "DZVP-MOLOPT-SR-GTH"
    potential: str = "GTH-PBE"
    kspacing: float = common.KSPACING     # Å⁻¹, 2π included
    eps_scf: float = 1e-6
    max_scf: int = 50
    charge: int = 0
    multiplicity: int = 1
    max_force: float = 4.5e-4             # hartree/bohr, CP2K's default
    max_iter: int = 200
    pressure_tolerance_bar: float = 100.0
    kpoints: tuple[int, int, int] | None = None   # None: from kspacing
    resp: dict = field(default_factory=dict)      # task charges: see resp_block
    extra: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)


def mesh_for(atoms, cfg: Settings) -> tuple[int, int, int]:
    if cfg.kpoints:
        return tuple(int(k) for k in cfg.kpoints)
    if not any(atoms.pbc):
        return (1, 1, 1)
    return common.kpoint_mesh(np.asarray(atoms.cell, float), cfg.kspacing, pbc=tuple(bool(p) for p in atoms.pbc))


CHARGES_BASIS = "TZV2P-MOLOPT-GTH"    # the charges task's default (ADR-0046: the basis moved sodalite's Si by 0.05 e)
RESP_DEFAULTS = {"sampling": "sphere", "vdw_table": "UFF", "rmin_scale": 1.0, "rmax_scale": 100.0, "stride": 2,
                 "repeat": True, "slab_atoms": None, "slab_range": (3.0, 5.0), "slab_length": 3.0,
                 "surf_direction": "auto", "equal": [], "sums": []}

AXES = {"X": 0, "Y": 1, "Z": 2}


def slab_sections(resp: dict, positions=None) -> list[dict]:
    """CP2K's SLAB_SAMPLING sections for ``resp``: ``{"atoms" (1-based), "direction"}`` each. CP2K takes a point when
    it lies ``slab_range`` Å from a listed atom along ``direction`` only (Z: above it; -Z: below it), so the two faces
    of a slab need two sections. ``surf_direction`` ``auto`` (the default) splits the atoms at the slab's mid-plane
    along z (the mean z of ``positions``, every atom's): those above get Z, those below -Z. An explicit direction
    (X, Y, Z, -X, -Y, -Z) puts every atom in one section."""
    atoms = [int(a) for a in resp["slab_atoms"]]
    d = str(resp.get("surf_direction") or "auto").upper()
    if d != "AUTO":
        if d.lstrip("-") not in AXES:
            raise ValueError(f"surf_direction {d!r}: auto, X, Y, Z, -X, -Y or -Z")
        return [{"atoms": atoms, "direction": d}]
    if positions is None:
        raise ValueError("surf_direction auto needs the atoms' positions")
    import numpy as np
    z = np.asarray(positions, float)[:, 2]
    mid = float(z.mean())
    up = [a for a in atoms if z[a - 1] >= mid]
    down = [a for a in atoms if z[a - 1] < mid]
    return [x for x in ({"atoms": up, "direction": "Z"}, {"atoms": down, "direction": "-Z"}) if x["atoms"]]


def resp_block(resp: dict | None, n_atoms: int, positions=None) -> list[str]:
    """CP2K's ``&PROPERTIES / &RESP`` for the ``charges`` task (CP2K 2022.1 keywords).

    ``sampling``: ``sphere`` takes every grid point outside each atom's van der Waals radius (``rmin_scale`` × the
    ``vdw_table`` radius, UFF by default as in Campañá 2009) and within ``rmax_scale`` × it (100: no upper limit in
    practice, the paper's choice); ``slab`` takes the points ``slab_range`` Å out from the atoms of ``slab_atoms``
    (1-based), within ``slab_length`` Å of each laterally, one section per face (``slab_sections``). ``stride``: every Nth grid
    point in each direction (CP2K's default 2). ``repeat``: the REPEAT functional (fits the potential's deviations
    from its mean, so the arbitrary offset of a periodic potential drops out; heavy atoms are then not restrained).
    ``equal``: groups of atoms (1-based) constrained to one charge; ``sums``: ``{"atoms", "target"}``, atoms (1-based)
    whose charges add up to ``target`` exactly (CP2K's linear constraint, a Lagrange row). The total charge is constrained to the
    system's (INTEGER_TOTAL_CHARGE, CP2K's default)."""
    r = {**RESP_DEFAULTS, **(resp or {})}
    L = ["  &PROPERTIES", "    &RESP"]
    if r["repeat"]:
        L.append("      USE_REPEAT_METHOD")
    st = r["stride"]
    st = [int(st)] * 3 if isinstance(st, (int, float)) else [int(x) for x in st]
    L.append(f"      STRIDE {st[0]} {st[1]} {st[2]}")
    if r["sampling"] == "sphere":
        L += ["      &SPHERE_SAMPLING", f"        AUTO_VDW_RADII_TABLE {r['vdw_table']}",
              f"        AUTO_RMIN_SCALE {float(r['rmin_scale']):g}", f"        AUTO_RMAX_SCALE {float(r['rmax_scale']):g}",
              "      &END SPHERE_SAMPLING"]
    elif r["sampling"] == "slab":
        atoms = r["slab_atoms"]
        if not atoms:
            raise ValueError("slab sampling needs the surface atoms (slab_atoms, 1-based)")
        if min(atoms) < 1 or max(atoms) > n_atoms:
            raise ValueError(f"slab_atoms: indices 1..{n_atoms}")
        lo, hi = (float(x) for x in r["slab_range"])
        for sec in slab_sections(r, positions):
            L += ["      &SLAB_SAMPLING", f"        ATOM_LIST {' '.join(str(a) for a in sec['atoms'])}",
                  f"        RANGE {lo:g} {hi:g}", f"        LENGTH {float(r['slab_length']):g}",
                  f"        SURF_DIRECTION {sec['direction']}", "      &END SLAB_SAMPLING"]
    else:
        raise ValueError(f"RESP sampling {r['sampling']!r}: sphere or slab")
    sums = r.get("sums") or []
    for g in r["equal"] or []:
        if len(g) < 2 or min(g) < 1 or max(g) > n_atoms:
            raise ValueError(f"an equal-charge group needs two or more atoms in 1..{n_atoms}: {g}")
        if not sums:
            L += ["      &CONSTRAINT", f"        ATOM_LIST {' '.join(str(int(a)) for a in g)}", "        EQUAL_CHARGES",
                  "      &END CONSTRAINT"]
            continue
        # CP2K 2022.1 keeps one EQUAL_CHARGES flag for every CONSTRAINT section (the last one read), so beside a sum
        # constraint an equal group is written as the rows q_first - q_k = 0 it would make (qs_resp.F)
        for b in g[1:]:
            L += ["      &CONSTRAINT", f"        ATOM_LIST {int(g[0])} {int(b)}", "        ATOM_COEF 1.0 -1.0",
                  "        TARGET 0.0", "      &END CONSTRAINT"]
    for c in sums:
        atoms = [int(a) for a in c["atoms"]]
        if not atoms or min(atoms) < 1 or max(atoms) > n_atoms or len(set(atoms)) != len(atoms):
            raise ValueError(f"a sum constraint needs distinct atoms in 1..{n_atoms}: {atoms}")
        L += ["      &CONSTRAINT", f"        ATOM_LIST {' '.join(map(str, atoms))}",
              f"        ATOM_COEF {' '.join(['1.0'] * len(atoms))}", f"        TARGET {float(c.get('target', 0.0)):g}",
              "      &END CONSTRAINT"]
    L += ["      &PRINT", "        &PROGRAM_RUN_INFO ON", "        &END PROGRAM_RUN_INFO", "      &END PRINT",
          "    &END RESP", "  &END PROPERTIES"]
    return L


CUBE_MAX_POINTS = 4_000_000          # about 55 MB of cube text


def grid_estimate(atoms, cfg: Settings) -> list[int]:
    """CP2K's real-space grid, estimated: |a_i| sqrt(CUTOFF in Ry) / pi points along each cell vector (bohr)."""
    return [int(np.ceil(np.linalg.norm(v) / 0.529177210903 * np.sqrt(cfg.cutoff_ry) / np.pi))
            for v in np.asarray(atoms.cell, float)]


def cube_stride(atoms, cfg: Settings) -> int:
    """The V_HARTREE_CUBE stride of a charges job: ``resp["cube_stride"]`` if given, else the smallest that keeps
    the cube under CUBE_MAX_POINTS (1 for a cellulose unit cell, 2 for a cellotetraose in its box)."""
    given = (cfg.resp or {}).get("cube_stride")
    if given:
        return int(given)
    n = grid_estimate(atoms, cfg)
    s = 1
    while np.prod([int(np.ceil(k / s)) for k in n]) > CUBE_MAX_POINTS:
        s += 1
    return s


def write_input(atoms, task: str, cfg: Settings | None = None, project: str = PROJECT,
                positions_from: str | None = None) -> str:
    """The CP2K input for ``atoms`` (ASE, with a cell: CP2K needs one even for a molecule) and ``task``.
    ``positions_from``: a CP2K restart file (an earlier run of the same job) whose positions replace the ones written
    here when CP2K starts; the cell stays the one written."""
    cfg = cfg or Settings()
    if task not in TASKS:
        raise ValueError(f"task {task!r}: one of {', '.join(TASKS)}")
    if not np.any(np.asarray(atoms.cell, float)):
        raise ValueError("the structure has no cell; CP2K needs one (put a molecule in a box with vacuum)")
    if task == "cell" and not all(atoms.pbc):
        raise ValueError("a cell relaxation needs a structure periodic in all three directions")
    resp = resp_block(cfg.resp, len(atoms), atoms.positions) if task == "charges" else []
    mesh = mesh_for(atoms, cfg)
    gamma = mesh == (1, 1, 1)
    stress = task in ("energy", "cell") and all(atoms.pbc)
    L = [f"# MolForge (ADR-0045): {task}, {cfg.functional}{'-D3(BJ)' if cfg.d3 else ''}, "
         f"cut-off {cfg.cutoff_ry:g}/{cfg.rel_cutoff_ry:g} Ry, k-points {'x'.join(map(str, mesh))}",
         "&GLOBAL", f"  PROJECT {project}", f"  RUN_TYPE {TASKS[task]}", "  PRINT_LEVEL LOW", "&END GLOBAL"]
    if positions_from:
        L += ["&EXT_RESTART", f"  RESTART_FILE_NAME {positions_from}", "  RESTART_DEFAULT .FALSE.",
              "  RESTART_POS .TRUE.", "&END EXT_RESTART"]
    L += ["&FORCE_EVAL", "  METHOD Quickstep"]
    if stress:
        L.append("  STRESS_TENSOR ANALYTICAL")
    L += ["  &DFT", "    BASIS_SET_FILE_NAME BASIS_MOLOPT", "    POTENTIAL_FILE_NAME GTH_POTENTIALS",
          f"    CHARGE {cfg.charge}", f"    MULTIPLICITY {cfg.multiplicity}"]
    if cfg.multiplicity != 1:
        L.append("    UKS")
    L += ["    &MGRID", f"      CUTOFF {cfg.cutoff_ry:g}", f"      REL_CUTOFF {cfg.rel_cutoff_ry:g}", "      NGRIDS 4",
          "    &END MGRID", "    &QS", "      EPS_DEFAULT 1.0E-12", "    &END QS",
          "    &SCF", f"      EPS_SCF {cfg.eps_scf:.1E}", f"      MAX_SCF {cfg.max_scf}"]
    if gamma:
        L += ["      SCF_GUESS ATOMIC", "      &OT", "        MINIMIZER DIIS",
              "        PRECONDITIONER FULL_SINGLE_INVERSE", "      &END OT",
              "      &OUTER_SCF", f"        EPS_SCF {cfg.eps_scf:.1E}", "        MAX_SCF 20", "      &END OUTER_SCF"]
    else:
        L += ["      SCF_GUESS ATOMIC", "      &DIAGONALIZATION", "        ALGORITHM STANDARD",
              "      &END DIAGONALIZATION", "      &MIXING", "        METHOD BROYDEN_MIXING", "        ALPHA 0.3",
              "      &END MIXING", "      ADDED_MOS 10"]
    L += ["    &END SCF", "    &XC", f"      &XC_FUNCTIONAL {cfg.functional}", "      &END XC_FUNCTIONAL"]
    if cfg.d3:
        L += ["      &VDW_POTENTIAL", "        POTENTIAL_TYPE PAIR_POTENTIAL", "        &PAIR_POTENTIAL",
              "          TYPE DFTD3(BJ)", "          PARAMETER_FILE_NAME dftd3.dat",
              f"          REFERENCE_FUNCTIONAL {cfg.functional}", "        &END PAIR_POTENTIAL",
              "      &END VDW_POTENTIAL"]
    L.append("    &END XC")
    if not gamma:
        L += ["    &KPOINTS", f"      SCHEME MONKHORST-PACK {mesh[0]} {mesh[1]} {mesh[2]}", "      SYMMETRY OFF",
              "    &END KPOINTS"]
    if task == "charges":           # the potential the charges were fitted to, for scoring other charge sets
        s = cube_stride(atoms, cfg)     # (molforge dft-score, ADR-0046)
        L += ["    &PRINT", "      &V_HARTREE_CUBE", f"        STRIDE {s} {s} {s}", "      &END V_HARTREE_CUBE",
              "    &END PRINT"]
    L += ["  &END DFT", "  &SUBSYS", "    &CELL"]
    for lab, v in zip("ABC", np.asarray(atoms.cell, float)):
        L.append(f"      {lab} {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}")
    per = "".join(x for x, p in zip("XYZ", atoms.pbc) if p) or "NONE"
    if task == "charges":           # CP2K fits periodic charges with XYZ periodicity only: a slab or a molecule
        per = "XYZ"                 # sits in its box with vacuum, as in Campañá 2009's isolated molecules
    L += [f"      PERIODIC {per}", "    &END CELL", "    &COORD"]
    for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.positions):
        L.append(f"      {s:2s} {x:16.10f} {y:16.10f} {z:16.10f}")
    L.append("    &END COORD")
    for el in sorted(set(atoms.get_chemical_symbols())):
        L += [f"    &KIND {el}", f"      BASIS_SET {cfg.basis}", f"      POTENTIAL {cfg.potential}", "    &END KIND"]
    L += ["  &END SUBSYS", "  &PRINT", "    &FORCES ON", "    &END FORCES"]
    if stress:
        L += ["    &STRESS_TENSOR ON", "    &END STRESS_TENSOR"]
    L += ["  &END PRINT", *resp, "&END FORCE_EVAL"]
    if task in ("relax", "cell"):
        L += ["&MOTION"]
        if task == "relax":
            L += ["  &GEO_OPT", "    OPTIMIZER BFGS", f"    MAX_ITER {cfg.max_iter}",
                  f"    MAX_FORCE {cfg.max_force:.1E}", "  &END GEO_OPT"]
        else:
            L += ["  &CELL_OPT", "    OPTIMIZER BFGS", "    TYPE DIRECT_CELL_OPT", f"    MAX_ITER {cfg.max_iter}",
                  f"    MAX_FORCE {cfg.max_force:.1E}", f"    PRESSURE_TOLERANCE {cfg.pressure_tolerance_bar:g}",
                  "  &END CELL_OPT"]
        L += ["&END MOTION"]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------ output
_E = re.compile(r"ENERGY\|\s*Total FORCE_EVAL \( QS \) energy \[(?:a\.u\.|hartree)\]:?\s*(\S+)")
_VER = re.compile(r"CP2K\|\s*version string:\s*(.+)")
_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def _f(x: str) -> float:
    return float(x.replace("D", "E").replace("d", "e"))


def _forces(lines: list[str]) -> list[np.ndarray]:
    """Every force block of the output, in hartree/bohr: the older ``ATOMIC FORCES in [a.u.]`` table and the
    ``FORCES|`` lines of CP2K 2023+."""
    blocks, i = [], 0
    while i < len(lines):
        ln = lines[i]
        if "ATOMIC FORCES in [a.u.]" in ln:
            rows, j = [], i + 1
            while j < len(lines) and "SUM OF ATOMIC FORCES" not in lines[j]:
                t = lines[j].split()
                if len(t) >= 6 and t[0].isdigit() and t[1].isdigit():
                    rows.append([_f(t[3]), _f(t[4]), _f(t[5])])
                j += 1
            blocks.append(np.array(rows, float))
            i = j
        elif re.match(r"\s*FORCES\|\s*Atomic forces", ln):
            rows, j = [], i + 1
            while j < len(lines) and lines[j].strip().startswith("FORCES|"):
                t = lines[j].split()
                if len(t) >= 5 and t[1].isdigit():
                    rows.append([_f(t[2]), _f(t[3]), _f(t[4])])
                j += 1
            blocks.append(np.array(rows, float))
            i = j
        i += 1
    return blocks


def _stresses(lines: list[str]) -> list[np.ndarray]:
    """Every stress tensor printed, in GPa (both layouts)."""
    out, i = [], 0
    while i < len(lines):
        ln = lines[i]
        new = re.match(r"\s*STRESS\|\s*(?:Analytical|Numerical) stress tensor \[GPa\]", ln)
        if new or re.match(r"\s*STRESS TENSOR \[GPa", ln):
            rows, j = [], i + 1
            while j < len(lines) and len(rows) < 3 and j < i + 8:
                t = lines[j].replace("STRESS|", " ").split()
                if len(t) == 4 and t[0].lower() in ("x", "y", "z"):
                    rows.append([_f(t[1]), _f(t[2]), _f(t[3])])
                j += 1
            if len(rows) == 3:
                out.append(np.array(rows, float))
            i = j
        i += 1
    return out


_RESP = re.compile(r"^\s*RESP\s+(\d+)\s+([A-Za-z]{1,2})\s+(" + _NUM + r")\s*$", re.M)


def _resp(text: str) -> dict | None:
    """The last ``RESP charges:`` table, with the fit's RMS and RRMS errors and number of points."""
    i = text.rfind("RESP charges:")
    if i < 0:
        return None
    rows = _RESP.findall(text[i:])
    if not rows:
        return None
    seen, q, sym = set(), [], []
    for idx, el, v in rows:                        # one table: stop when an index repeats
        if idx in seen:
            break
        seen.add(idx)
        sym.append(el)
        q.append(_f(v))
    rms = re.findall(r"Root-mean-square \(RMS\) error of RESP fit:\s*(" + _NUM + ")", text)
    rrms = re.findall(r"\(RRMS\) error of RESP fit:\s*(" + _NUM + ")", text)
    npts = re.findall(r"Number of fitting points found:\s*(\d+)", text)
    return {"symbols": sym, "charges": q, "total": float(sum(q)),
            "rms_hartree": _f(rms[-1]) if rms else None, "rrms": _f(rrms[-1]) if rrms else None,
            "points": int(npts[-1]) if npts else None}


def read_output(path: Path) -> dict:
    """What MolForge reports from one CP2K output: energies (eV, the last is the final), the final forces (eV/Å),
    the final stress (GPa), SCF and optimisation convergence, the version and any ``ABORT``."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    energies = [_f(m.group(1)) * HARTREE_EV for m in _E.finditer(text)]
    fb, sb = _forces(lines), _stresses(lines)
    ver = _VER.search(text)
    ddir = re.search(r"CP2K\|\s*Data directory path\s+(\S+)", text)
    abort = re.search(r"\[ABORT\].*?\n(.*?)\n\s*\*{5,}", text, re.S)
    out = {"file": Path(path).name, "version": ver.group(1).strip() if ver else None,
           "data_directory": ddir.group(1) if ddir else None,
           "energies_eV": energies, "energy_eV": energies[-1] if energies else None,
           "forces_eV_A": (fb[-1] * HA_BOHR_EV_A).tolist() if fb else None,
           "stress_GPa": sb[-1].tolist() if sb else None,
           "scf_not_converged": len(re.findall(r"SCF run NOT converged", text)),
           "optimisation_converged": ("GEOMETRY OPTIMIZATION COMPLETED" in text) or None,
           "optimisation_max_steps": "MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED" in text,
           "ended_normally": "PROGRAM ENDED AT" in text,
           "abort": re.sub(r"[\s*]+", " ", abort.group(1)).strip() if abort else None,
           "resp": _resp(text)}
    if fb:
        f = fb[-1] * HA_BOHR_EV_A
        out["max_force_eV_A"] = float(np.linalg.norm(f, axis=1).max()) if len(f) else None
    if sb:
        out["pressure_GPa"] = float(np.trace(sb[-1]) / 3.0)
    return out


def final_structure(folder: Path, project: str = PROJECT):
    """The last structure of a relaxation, from CP2K's restart file (``<project>-1.restart``), or None."""
    from ase.io import read
    p = Path(folder) / f"{project}-1.restart"
    if not p.exists():
        return None
    return read(str(p), format="cp2k-restart")
