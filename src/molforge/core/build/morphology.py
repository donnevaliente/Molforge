"""Crystal morphology (ADR-0048): which faces a crystal grows, and the shape (habit) they make.

**BFDH** (Bravais 1866; Friedel, *Bull. Soc. Fr. Minéral.* 30, 326, 1907; Donnay and Harker, *Am. Mineral.* 22, 446,
1937): a face's growth rate is taken inversely proportional to its interplanar spacing, after the space group's
reflection conditions. A face (h k l) whose reflection is systematically absent takes the spacing of its first allowed
multiple: d_eff = d_hkl / n, n the smallest integer with n(h k l) allowed. The absences come from the crystal's own
symmetry operations (spglib): (h k l) is absent when some operation {R | t} has hR = h and h·t not an integer, for then
every atom's contribution to the structure factor cancels its image's.

**Attachment energy** (Hartman and Perdok 1955; Hartman and Bennema, *J. Cryst. Growth* 49, 145, 1980) gives each
face a growth rate proportional to |E_att|; :func:`habit` takes either.

**Habit** (the Wulff construction): each face's plane at a distance from the centre proportional to its growth rate;
the crystal is the inner envelope of the planes. Built here from the half-spaces with SciPy, with the crystal's own
point group for the equivalent faces (pymatgen's ``WulffShape`` uses the lattice's symmetry, which can be higher).
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field
from functools import reduce

import numpy as np

from molforge.core.build import crystal as cx

MAX_INDEX = 4            # Miller indices searched, |h|, |k|, |l| <= this
MAX_FAMILIES = 15        # ADR-0048 b: at most this many face families ...
D_FRACTION = 1.0 / 3.0   # ... and only those with d_eff >= d_max * this
TOL = 1e-6


class MorphologyError(ValueError):
    pass


@dataclass
class Face:
    """One face family (a form): the symmetry-equivalent faces of the crystal's Laue group."""

    hkl: tuple[int, int, int]            # the representative, as listed
    members: list[tuple[int, int, int]]  # every face of the form
    d_hkl: float                         # Å, the spacing of (h k l) itself
    order: int                           # n: the first allowed reflection is n(h k l)
    rate: float = 0.0                    # the growth rate the habit uses (1/d_eff for BFDH, |E_att| otherwise)
    area_pct: float = 0.0                # the form's share of the habit's surface
    notes: list[str] = field(default_factory=list)

    @property
    def d_eff(self) -> float:
        return self.d_hkl / self.order

    @property
    def multiplicity(self) -> int:
        return len(self.members)

    def label(self) -> str:
        return "{" + " ".join(str(x) for x in self.hkl) + "}"


@dataclass
class Habit:
    vertices: np.ndarray                 # Å-scaled (arbitrary units: distances are growth rates)
    facets: list[tuple[int, list[int]]]  # (index into faces, the facet's vertex indices in order)
    extents: np.ndarray                  # the shape's extents along its principal axes, longest first
    axes: np.ndarray                     # rows: those axes (unit vectors, Cartesian)

    @property
    def aspect_ratio(self) -> float:
        return float(self.extents[0] / self.extents[-1])


@dataclass
class Morphology:
    name: str
    space_group: str
    method: str
    faces: list[Face]
    habit: Habit
    notes: list[str] = field(default_factory=list)
    extra: dict = field(default_factory=dict)

    def report(self) -> dict:
        return {
            "name": self.name, "space_group": self.space_group, "method": self.method,
            "faces": [{"hkl": list(f.hkl), "multiplicity": f.multiplicity, "d_hkl_A": round(f.d_hkl, 4),
                       "order": f.order, "d_eff_A": round(f.d_eff, 4), "rate": f.rate,
                       "area_pct": round(f.area_pct, 2), "notes": f.notes} for f in self.faces],
            "aspect_ratio": round(self.habit.aspect_ratio, 3),
            "extents_relative": [round(float(x / self.habit.extents[0]), 4) for x in self.habit.extents],
            "axes": np.round(self.habit.axes, 4).tolist(), "notes": self.notes, **self.extra,
        }

    def text(self) -> str:
        att = self.method.startswith("attachment")
        lines = [f"{self.name}: {self.space_group}, {self.method}",
                 f"  {'face':<12} {'mult':>4} {'d(hkl) Å':>9} {'n':>2} {'d_eff Å':>8} "
                 + (f"{'E_att kcal/mol':>15} " if att else "") + f"{'area %':>7}"]
        for f in self.faces:
            lines.append(f"  {f.label():<12} {f.multiplicity:>4} {f.d_hkl:>9.3f} {f.order:>2} {f.d_eff:>8.3f} "
                         + (f"{-f.rate:>15.2f} " if att else "") + f"{f.area_pct:>7.1f}")
        e = self.habit.extents / self.habit.extents[0]
        lines.append(f"  habit: aspect ratio {self.habit.aspect_ratio:.2f} (extents {e[0]:.2f} : {e[1]:.2f} : "
                     f"{e[2]:.2f})")
        lines += [f"  {n}" for n in self.notes]
        return "\n".join(lines)


# ---------------------------------------------------------------- symmetry

def _symmetry(cr: cx.Crystal):
    import spglib
    ds = spglib.get_symmetry((cr.cell, cr.frac, cr.z), symprec=cx.SYMPREC)
    if ds is None:
        raise MorphologyError("spglib found no symmetry for this crystal")
    return np.asarray(ds["rotations"], int), np.asarray(ds["translations"], float)


def absent(h, rotations, translations) -> bool:
    """True when reflection h is systematically absent (an operation with hR = h whose phase h·t is not whole)."""
    h = np.asarray(h, int)
    for R, t in zip(rotations, translations):
        if np.array_equal(h @ R, h):
            ph = float(h @ t)
            if abs(ph - round(ph)) > 1e-3:
                return True
    return False


def laue_orbit(h, rotations) -> list[tuple[int, int, int]]:
    """The faces equivalent to h under the point group plus inversion (equal spacing and BFDH rate)."""
    out = set()
    for R in rotations:
        g = tuple(int(x) for x in np.asarray(h, int) @ R)
        out.add(g)
        out.add(tuple(-x for x in g))
    return sorted(out, reverse=True)


def d_spacing(cell: np.ndarray, h) -> float:
    G = np.linalg.inv(cell).T                       # rows: reciprocal vectors (no 2π)
    return float(1.0 / np.linalg.norm(np.asarray(h, float) @ G))


def _canonical(orbit) -> tuple[int, int, int]:
    """The listed member of a form: most non-negative indices, then largest (h, k, l)."""
    return max(orbit, key=lambda g: (sum(x >= 0 for x in g), g))


# ---------------------------------------------------------------- BFDH

def bfdh_faces(cr: cx.Crystal, max_index: int = MAX_INDEX, max_families: int = MAX_FAMILIES,
               d_fraction: float = D_FRACTION) -> list[Face]:
    """The face families of largest d_eff (ADR-0048 b), each with its order n from the reflection conditions."""
    rot, tr = _symmetry(cr)
    seen: set[tuple[int, int, int]] = set()
    faces: list[Face] = []
    rng = range(-max_index, max_index + 1)
    for h in itertools.product(rng, rng, rng):
        if h == (0, 0, 0) or h in seen or reduce(math.gcd, (abs(x) for x in h)) != 1:
            continue
        orbit = laue_orbit(h, rot)
        seen.update(orbit)
        n = 1
        while absent(tuple(n * x for x in h), rot, tr):
            n += 1
            if n > 12:
                break
        rep = _canonical(orbit)
        faces.append(Face(rep, orbit, d_spacing(cr.cell, rep), n))
    faces.sort(key=lambda f: (-f.d_eff, f.hkl))
    if not faces:
        raise MorphologyError("no faces found")
    dmax = faces[0].d_eff
    keep = [f for f in faces if f.d_eff >= dmax * d_fraction - TOL][:max_families]
    for f in keep:
        f.rate = 1.0 / f.d_eff
        if f.order > 1:
            f.notes.append(f"({' '.join(map(str, f.hkl))}) is absent; d from ({' '.join(str(f.order * x) for x in f.hkl)})")
    return keep


# ---------------------------------------------------------------- Wulff

def habit(cell: np.ndarray, faces: list[Face]) -> Habit:
    """The Wulff shape: plane i at distance rate_i along its normal; facet areas set each face's area_pct."""
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    G = np.linalg.inv(cell).T
    normals, dist, owner = [], [], []
    for k, f in enumerate(faces):
        for m in f.members:
            v = np.asarray(m, float) @ G
            normals.append(v / np.linalg.norm(v))
            dist.append(f.rate)
            owner.append(k)
    normals, dist = np.array(normals), np.array(dist)
    hs = np.hstack([normals, -dist[:, None]])     # n·x - d <= 0
    try:
        pts = HalfspaceIntersection(hs, np.zeros(3)).intersections
    except Exception as e:  # Qhull: the faces do not close the shape
        raise MorphologyError(f"the faces do not enclose a shape ({e}); allow more faces") from None
    pts = np.unique(np.round(pts, 9), axis=0)
    hull = ConvexHull(pts)
    area = np.zeros(len(faces))
    facets: list[tuple[int, list[int]]] = []
    for i, (n, d) in enumerate(zip(normals, dist)):
        on = np.where(np.abs(pts @ n - d) < 1e-6 * max(1.0, d))[0]
        if len(on) < 3:
            continue
        c = pts[on].mean(axis=0)
        u = pts[on[0]] - c
        u /= np.linalg.norm(u)
        w = np.cross(n, u)
        ang = np.arctan2((pts[on] - c) @ w, (pts[on] - c) @ u)
        ring = [int(x) for x in on[np.argsort(ang)]]
        P = pts[ring]
        a = 0.5 * abs(float(np.dot(n, sum(np.cross(P[j], P[(j + 1) % len(P)]) for j in range(len(P))))))
        if a <= 1e-12:
            continue
        area[owner[i]] += a
        facets.append((owner[i], ring))
    total = float(hull.area)
    for k, f in enumerate(faces):
        f.area_pct = 100.0 * area[k] / total if total else 0.0
    X = pts - pts.mean(axis=0)
    _, vec = np.linalg.eigh(X.T @ X)
    axes = vec[:, ::-1].T
    ext = np.array([float(np.ptp(X @ a)) for a in axes])
    o = np.argsort(-ext)
    return Habit(pts, facets, ext[o], axes[o])


def bfdh(cr: cx.Crystal, max_index: int = MAX_INDEX, max_families: int = MAX_FAMILIES,
         d_fraction: float = D_FRACTION) -> Morphology:
    faces = bfdh_faces(cr, max_index, max_families, d_fraction)
    h = habit(cr.cell, faces)
    shown = [f for f in faces if f.area_pct > 0.05]
    notes = [f"{len(faces)} face families considered (d_eff >= {d_fraction:.2f} × d_max, at most {max_families}); "
             f"{len(shown)} appear on the habit"]
    return Morphology(cr.name, cr.space_group(), "BFDH (growth rate ∝ 1/d_eff)", faces, h, notes)


# ---------------------------------------------------------------- output

def write_obj(m: Morphology, path) -> None:
    """The habit as a Wavefront OBJ, one group per face family, scaled to a longest extent of 10."""
    s = 10.0 / float(m.habit.extents[0])
    V = (m.habit.vertices - m.habit.vertices.mean(axis=0)) * s
    lines = [f"# {m.name}: {m.method}", *(f"v {x:.6f} {y:.6f} {z:.6f}" for x, y, z in V)]
    for k, f in enumerate(m.faces):
        rings = [r for (o, r) in m.habit.facets if o == k]
        if not rings:
            continue
        lines.append(f"g {f.label().strip('{}').replace(' ', '_')}")
        lines += ["f " + " ".join(str(i + 1) for i in r) for r in rings]
    from pathlib import Path
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_png(m: Morphology, path, view=(25.0, 35.0)) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    V = m.habit.vertices - m.habit.vertices.mean(axis=0)
    fig = plt.figure(figsize=(5, 5), dpi=150)
    ax = fig.add_subplot(111, projection="3d")
    shown = [k for k in range(len(m.faces)) if any(o == k for o, _ in m.habit.facets)]
    cmap = plt.get_cmap("tab10")
    for j, k in enumerate(shown):
        polys = [V[r] for (o, r) in m.habit.facets if o == k]
        ax.add_collection3d(Poly3DCollection(polys, facecolor=cmap(j % 10), edgecolor="#333333", linewidths=0.6,
                                             alpha=0.9, label=m.faces[k].label()))
    r = float(np.abs(V).max())
    ax.set_xlim(-r, r), ax.set_ylim(-r, r), ax.set_zlim(-r, r)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(*view)
    ax.set_axis_off()
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    ax.set_title(f"{m.name}: {m.method.split(' (')[0]}", fontsize=10)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- attachment energy (ADR-0048 §3)

LATTICE_CUTOFF = 12.0     # Å, the pair cutoff of every lattice sum (no tail correction: a slice is not homogeneous)
KSPACE_ACC = 1.0e-6       # PPPM relative accuracy for lattice energies
MOL_BOX = 60.0            # Å, the cube an isolated molecule's energy is taken in
SLICE_VACUUM = 40.0       # Å above a slice
SLAB_FACTOR = 3.0         # the slice's cell is this many times (thickness + vacuum) tall, as LAMMPS's slab 3.0
RELAX_CYCLES = 40         # position minimisations and cell strains at most ...
RELAX_P_TOL = 20.0        # ... until the norm of the pressure components is below this (atm)
RELAX_MODULUS = 1.0e5     # atm, the first guess of each component's stiffness; later ones are secants
RELAX_MAX_STRAIN = 0.02   # the largest strain of one cycle
STRAIN_WARN = 0.02        # the lattice gate (ADR-0048 c, as ADR-0032)
KCAL_TO_KJ = 4.184


@dataclass
class Cut:
    shift: float          # Å, the cut's height in [0, d_hkl)
    molecules: int
    e_slice: float        # kcal/mol per molecule, intermolecular
    e_att: float          # kcal/mol per molecule
    dipole_term: float = 0.0   # kcal/mol per molecule: 2π μ_n² / v, the slice's depolarisation (polar faces)


def _lattice_styles(s) -> list[str]:
    """The force field's styles for a lattice sum: pair cutoff LATTICE_CUTOFF, no tail correction, tight PPPM."""
    from molforge.core.benchmark import _styles
    out = []
    for ln in _styles(s):
        w = ln.split()
        if w[0] == "pair_style" and len(w) >= 3 and w[1] in ("lj/cut/coul/long", "lj/charmm/coul/long"):
            ln = f"pair_style      {w[1]} {LATTICE_CUTOFF:g}"
        elif w[0] == "pair_modify":
            ln = ln.replace("tail yes", "tail no")
        elif w[0] == "kspace_style" and len(w) >= 3:
            ln = f"kspace_style    {w[1]} {KSPACE_ACC:g}"
        out.append(ln)
    if not any(ln.split()[0] == "pair_modify" for ln in out):
        at = next(i for i, ln in enumerate(out) if ln.split()[0] == "pair_style")
        out.insert(at + 1, "pair_modify     tail no")
    return out


def _energy_input(s) -> str:
    st = _lattice_styles(s)
    ks = [ln for ln in st if ln.split()[0] in ("kspace_style", "kspace_modify")]
    st = [ln for ln in st if ln not in ks]
    lines = ["# MolForge: crystal morphology lattice energy (ADR-0048)", *st, "read_data       data.in", *ks,
             "include         ff.params", "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
             "thermo_style    custom step pe press vol cella cellb cellc cellalpha cellbeta cellgamma",
             "thermo          100", "variable        e equal pe"]
    lines += ["run             0", 'print           "MOLFORGE_PE ${e}"', ""]
    return "\n".join(lines)


def _run_energy(s, folder, threads=4, accel="omp") -> float:
    from pathlib import Path

    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    d = Path(folder)
    d.mkdir(parents=True, exist_ok=True)
    write_data(s, d / "data.in")
    write_params(s, d / "ff.params")
    (d / "in.energy").write_text(_energy_input(s), encoding="utf-8", newline="\n")
    res = engine.run(d, "in.energy", accel=accel, threads=threads)
    txt = (d / "log.lammps").read_text(encoding="utf-8", errors="replace")
    vals = [ln.split()[1] for ln in txt.splitlines() if ln.startswith("MOLFORGE_PE ")]
    if res.returncode != 0 or res.errors or not vals:
        raise MorphologyError(f"the LAMMPS energy in {d} failed: {res.errors[:3] or 'no energy printed'}")
    return float(vals[-1])


_COMPS = ("pxx", "pyy", "pzz", "pxy", "pxz", "pyz")


def relax_cell(s, folder, tri: bool, threads=4, accel="omp", log=None, fixed_cell: bool = False) -> dict:
    """The force field's 0 K crystal: positions minimised at a fixed cell, then the cell strained by each pressure
    component over that component's stiffness, again, until the norm of the components is below RELAX_P_TOL.
    The first stiffness is RELAX_MODULUS, later ones the secant of the last two cycles, each strain capped at
    RELAX_MAX_STRAIN. (LAMMPS's fix box/relax stops here with the positions unrelaxed, and the pressure, thousands of
    atm for urea, comes back once they relax.) With ``fixed_cell`` only the positions are minimised, once, and the
    pressure left in the measured cell is reported. Writes ``relaxed.data`` in ``folder``; returns the history."""
    from pathlib import Path

    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    say = log or (lambda m: None)
    d = Path(folder)
    d.mkdir(parents=True, exist_ok=True)
    write_data(s, d / "cycle_0.data")
    write_params(s, d / "ff.params")
    st = _lattice_styles(s)
    ks = [ln for ln in st if ln.split()[0] in ("kspace_style", "kspace_modify")]
    st = [ln for ln in st if ln not in ks]
    comps = _COMPS if tri else _COMPS[:3]
    eps = np.zeros(len(comps))
    mod = np.full(len(comps), RELAX_MODULUS)
    hist: list[dict] = []
    prev = None
    for k in range(RELAX_CYCLES):
        strain = ""
        if np.any(eps):
            strain = (f"change_box      all x scale {1 + eps[0]:.10f} y scale {1 + eps[1]:.10f} "
                      f"z scale {1 + eps[2]:.10f}")
            if tri:
                strain += f" xy delta $({eps[3]:.10f}*ly) xz delta $({eps[4]:.10f}*lz) yz delta $({eps[5]:.10f}*lz)"
            strain += " remap units box"
        inp = ["# MolForge: crystal morphology, cell relaxation cycle (ADR-0048)", *st,
               f"read_data       cycle_{k}.data", *ks, "include         ff.params", "neighbor        2.0 bin",
               "neigh_modify    delay 0 every 1 check yes", *([strain] if strain else []),
               "thermo_style    custom step pe press", "thermo          500", "min_style       cg",
               "minimize        1e-14 1e-10 20000 200000",
               'print           "MOLFORGE_P ' + " ".join(f"$({c}:%.4f)" for c in comps) + ' $(pe:%.6f)"',
               f"write_data      cycle_{k + 1}.data nocoeff", ""]
        (d / "in.relax").write_text("\n".join(inp), encoding="utf-8", newline="\n")
        res = engine.run(d, "in.relax", accel=accel, threads=threads)
        txt = (d / "log.lammps").read_text(encoding="utf-8", errors="replace")
        row = [ln.split()[1:] for ln in txt.splitlines() if ln.startswith("MOLFORGE_P ")]
        if res.returncode != 0 or res.errors or not row:
            raise MorphologyError(f"the cell relaxation's cycle {k + 1} failed in {d}: {res.errors[:3]}")
        p = np.array([float(x) for x in row[-1][:len(comps)]])
        norm = float(np.linalg.norm(p))
        hist.append({"cycle": k + 1, "pressure_atm": p.round(2).tolist(), "norm_atm": norm,
                     "pe": float(row[-1][-1]), "strain": eps.round(6).tolist()})
        say(f"cell relaxation cycle {k + 1}: pressure norm {norm:.1f} atm")
        if norm < RELAX_P_TOL or fixed_cell:
            (d / f"cycle_{k + 1}.data").replace(d / "relaxed.data")
            return {"cycles": k + 1, "pressure_norm_atm": norm, "history": hist, "converged": True,
                    "fixed_cell": fixed_cell}
        if prev is not None:
            for i in range(len(comps)):
                if abs(eps[i]) > 1e-7:
                    m = -(p[i] - prev[i]) / eps[i]
                    if m > 0.05 * RELAX_MODULUS:
                        mod[i] = min(m, 20 * RELAX_MODULUS)
        eps = np.clip(p / mod, -RELAX_MAX_STRAIN, RELAX_MAX_STRAIN)
        prev = p
    (d / f"cycle_{RELAX_CYCLES}.data").replace(d / "relaxed.data")
    return {"cycles": RELAX_CYCLES, "pressure_norm_atm": float(hist[-1]["norm_atm"]), "history": hist,
            "converged": False, "fixed_cell": False}


QQR2E = 332.06371        # kcal Å / (mol e²), LAMMPS real units


def slice_system(ts, vacuum: float = SLICE_VACUUM):
    """A slice in a 3D-periodic cell SLAB_FACTOR times (thickness + vacuum) tall, and the Yeh–Berkowitz term
    2π M_z² / V (kcal/mol) to add to its energy. This is what LAMMPS's ``kspace_modify slab`` does, done by hand
    because LAMMPS refuses that keyword in a triclinic cell, which an oblique surface needs (Yeh and Berkowitz,
    *J. Chem. Phys.* 111, 3155, 1999)."""
    from molforge.core.model.system import Cell
    pos = ts.positions.copy()
    pos[:, 2] -= pos[:, 2].min()
    thick = float(pos[:, 2].max())
    lz = SLAB_FACTOR * (thick + vacuum)
    pos[:, 2] += (lz - thick) / 2.0
    ts.atoms["position"] = pos
    m = np.asarray(ts.cell.matrix, float).copy()
    m[2] = [0.0, 0.0, lz]
    ts.cell = Cell(m)
    q = np.asarray(ts.atoms["charge"], float)
    mz = float(np.sum(q * pos[:, 2]))
    vol = float(abs(np.linalg.det(m)))
    return ts, 2.0 * math.pi * QQR2E * mz * mz / vol, mz


def _isolated(t, pos, box: float = MOL_BOX):
    from molforge.core.model.system import Cell
    m = t.copy()
    p = np.asarray(pos, float)
    m.atoms["position"] = p - p.mean(axis=0) + box / 2.0
    m.cell = Cell(np.eye(3) * box)
    return m


MIN_WIDTH = 2.0 * LATTICE_CUTOFF   # Å: every periodic width of a bulk cell or slice is at least this


def repeats_for(cell: np.ndarray, width: float = MIN_WIDTH) -> tuple[int, ...]:
    """Repeats of each cell vector so that every periodic width (the distance between opposite faces) is at least
    ``width``. A smaller cell puts atoms within the cutoff of periodic images of their own bonded neighbours, which
    LAMMPS excludes by atom ID as if they were the bonded pair: real intermolecular interactions go missing."""
    m = np.asarray(cell, float)
    vol = abs(float(np.linalg.det(m)))
    out = []
    for k in range(len(m)):
        a, b = m[(k + 1) % 3], m[(k + 2) % 3]
        out.append(max(1, math.ceil(width / (vol / float(np.linalg.norm(np.cross(a, b)))) - 1e-9)))
    return tuple(out)


def _bulk_box(cr: cx.Crystal, sp, typed, reps):
    """The typed crystal repeated ``reps`` times, molecule by molecule (each a copy of its typed species), with the
    unit cell's molecules first, so that they can be read back."""
    from molforge.core.build.packmol import combine_forcefields
    from molforge.core.model.system import Cell, System
    tri, rot = cx.lower_triangular(cr.cell)
    pos = cr.unwrapped() @ rot.T
    shifts = [np.array(x) for x in itertools.product(*(range(r) for r in reps))]
    out = System(f"{cr.name}_{'x'.join(map(str, reps))}")
    combine_forcefields(out, list(typed))
    for k, t in enumerate(typed):
        out.replicate_molecule(t, [pos[idx] + sh @ tri for sh in shifts for idx in sp.placements[k]])
    out.cell = Cell(tri * np.asarray(reps, float)[:, None])
    return out


LATTICES = ("relaxed", "measured", "as-given")


def relax_crystal(cr: cx.Crystal, sp, typed, folder, threads=4, accel="omp", log=None, lattice: str = "relaxed"):
    """The force field's 0 K crystal (ADR-0048 c): positions, then cell and positions, then positions, in a supercell
    at least MIN_WIDTH wide each way. With ``lattice="measured"`` the cell stays the CIF's and only the positions are
    minimised; with ``lattice="as-given"`` the CIF's cell and positions are used as they are, nothing minimised (as
    HABIT, which sums a published potential over the measured structure; the CIF must hold its hydrogens). Returns the relaxed unit crystal (its molecules in ``typed``'s atom order), its
    species, the total energy per molecule and the intermolecular lattice energy per molecule (kcal/mol) of the
    perfect crystal built from it, and the strain against the CIF."""
    from pathlib import Path

    from molforge.core.io.lammps_data import read_data
    reps = repeats_for(cx.lower_triangular(cr.cell)[0])
    box = _bulk_box(cr, sp, typed, reps)
    n_cell = sum(len(p) for p in sp.placements)
    if lattice not in LATTICES:
        raise MorphologyError(f"lattice is one of {', '.join(LATTICES)}, not {lattice!r}")
    if lattice == "as-given":
        rx = {"cycles": 0, "converged": None, "pressure_norm_atm": None}
        rpos = np.asarray(box.positions, float)
        cell = np.asarray(box.cell.matrix, float) / np.asarray(reps, float)[:, None]
    else:
        rx = relax_cell(box, Path(folder) / "bulk_relax", not box.cell.is_orthogonal, threads, accel, log,
                        fixed_cell=lattice == "measured")
        r = read_data(Path(folder) / "bulk_relax" / "relaxed.data")
        rpos = r.positions
        cell = np.asarray(r.cell.matrix, float) / np.asarray(reps, float)[:, None]
    # the unit cell's molecules: the first copy of each species' placements (shift 0 comes first)
    n_shift = int(np.prod(reps))
    keep, at = [], 0
    for k, t in enumerate(typed):
        nk = len(sp.placements[k]) * t.n_atoms
        keep.extend(range(at, at + nk))
        at += nk * n_shift
    keep = np.array(keep)
    z = np.asarray(box.atoms["element"], int)[keep]
    frac = (rpos[keep] @ np.linalg.inv(cell)) % 1.0
    if lattice in ("measured", "as-given"):
        cell = np.asarray(cx.lower_triangular(cr.cell)[0], float)    # exactly the CIF's, not read back rounded
    out = cx.Crystal(f"{cr.name}_ff", z, frac, cell, {**cr.meta, "relaxed": {
        "relaxed": "force field, 0 K", "measured": "force field, 0 K, positions only in the CIF's cell",
        "as-given": "not relaxed: the CIF's cell and positions"}[lattice]})
    p0, p1 = np.array(cr.cellpar()), np.array(out.cellpar())
    strain = {k: float((b - a) / a) for k, a, b in zip(("a", "b", "c", "alpha", "beta", "gamma"), p0, p1)}
    sp1 = out.species()
    if [len(p) for p in sp1.placements] != [len(p) for p in sp.placements]:
        raise MorphologyError("the relaxed crystal's molecules are not the CIF's: the force field changed them")
    # the perfect crystal rebuilt from the relaxed unit cell, as the slices are, and its molecules alone
    reps1 = repeats_for(cx.lower_triangular(out.cell)[0])
    e_bulk = _run_energy(_bulk_box(out, sp1, typed, reps1), Path(folder) / "bulk", threads=threads, accel=accel)
    n_bulk = n_cell * int(np.prod(reps1))
    unwr = out.unwrapped()
    e_intra = 0.0
    for k, (t, plist) in enumerate(zip(typed, sp1.placements)):
        for j, idx in enumerate(plist):
            e_intra += _run_energy(_isolated(t, unwr[idx]), Path(folder) / f"mol_{k + 1}_{j + 1}", threads=1,
                                   accel="cpu")
    e_mol = e_bulk / n_bulk
    out.meta["relax"] = {"supercell": list(reps), "cycles": rx["cycles"], "converged": rx["converged"],
                         "pressure_norm_atm": (None if rx["pressure_norm_atm"] is None
                                               else round(rx["pressure_norm_atm"], 2)), "tolerance_atm": RELAX_P_TOL,
                         "lattice": lattice}
    return out, sp1, e_mol, e_mol - e_intra / n_cell, strain


def attachment_energies(cr: cx.Crystal, typed, faces: list[Face], folder, threads=4, accel="omp", log=None,
                        lattice: str = "relaxed"):
    """E_att = E_latt − E_slice for every face family and every whole-molecule cut of its d_eff slice (Hartman and
    Bennema 1980). E_slice and E_latt are intermolecular energies per molecule at the relaxed crystal's geometry; the
    intramolecular parts cancel in E_att, so E_att = E_bulk/N − E_sliceslab/N_s. Returns (relaxed crystal, report)."""
    from pathlib import Path

    from molforge.core.build import cleave as cl
    say = log or (lambda m: None)
    sp = cr.species()
    if any(abs(float(np.sum(t.atoms["charge"]))) > 1e-3 for t in typed):
        raise MorphologyError("attachment energies are built for neutral molecules only")
    measured = lattice == "measured"
    given = lattice == "as-given"
    say(f"{cr.name}: the CIF's cell and positions as given (nothing minimised)" if given else
        f"relaxing {cr.name} with the force field (0 K, " + ("positions only, in the CIF's cell)" if measured else
                                                              "cell and positions)"))
    cr1, sp1, e_bulk_mol, e_latt, strain = relax_crystal(cr, sp, typed, Path(folder), threads, accel, log, lattice)
    v_mol = abs(float(np.linalg.det(np.asarray(cr1.cell, float)))) / sum(len(p) for p in sp1.placements)
    worst = max(abs(v) for k, v in strain.items() if k in "abc")
    rx = cr1.meta.get("relax", {})
    if given:
        relax_note = "nothing minimised: the CIF's cell and atom positions, hydrogens included, as given"
        notes = ["lattice: the CIF's (measured) structure as given, as HABIT; the force field's own minimum is "
                 "not sought"]
    elif measured:
        relax_note = (f"positions minimised in a {'×'.join(map(str, rx.get('supercell', [])))} supercell of the CIF's "
                      f"cell; the force field's pressure there is {rx.get('pressure_norm_atm')} atm (norm)")
        notes = ["lattice: the CIF's (measured) cell, held fixed; positions minimised with the force field. The "
                 "force field does not hold this cell at zero pressure"]
    else:
        relax_note = (f"cell relaxed in a {'×'.join(map(str, rx.get('supercell', [])))} supercell, "
                      f"{rx.get('cycles')} cycle(s), pressure norm {rx.get('pressure_norm_atm')} atm at the end")
        notes = [f"lattice relaxed with the force field: largest length strain {100 * worst:+.2f} % against the CIF"
                 if worst <= STRAIN_WARN else
                 f"WARNING: the force field's lattice is {100 * worst:.1f} % from the CIF (gate "
                 f"{100 * STRAIN_WARN:.0f} %): the attachment energies are for a crystal the force field does not "
                 "hold at its measured size"]
    if not (measured or given) and not rx.get("converged"):
        notes.append(f"WARNING: the cell relaxation did not converge ({relax_note})")
    else:
        notes.append(relax_note)
    say(f"E_latt {e_latt:.2f} kcal/mol per molecule (intermolecular); {'; '.join(notes)}")
    n_cell = sum(len(p) for p in sp1.placements)
    rows = {}
    for f in faces:
        body, Ls, d, spx = cl.oriented_body(cr1, f.hkl)
        span = d / f.order
        cuts = [c for c in cl.cut_heights([p.mean(axis=0)[2] for p, _ in body], d) if c < span - 1e-6] or \
            cl.cut_heights([p.mean(axis=0)[2] for p, _ in body], d)[:1]
        out = []
        for k, c in enumerate(cuts):
            rep2 = repeats_for(np.array([Ls[0], Ls[1], [0.0, 0.0, 1.0]]))[:2]
            slab, info = cl.build_molecular(cr1, f.hkl, c, 1, rep2, SLICE_VACUUM, _cache=(body, Ls, d, spx),
                                            span=span)
            ns = int(info["molecules"])
            if ns * f.order != n_cell * rep2[0] * rep2[1]:
                raise MorphologyError(f"the {f.label()} slice at {c:.2f} Å holds {ns} molecules, not "
                                      f"{n_cell} × {rep2[0] * rep2[1]} / {f.order}")
            ts, e_yb, mz = slice_system(cl.assemble_slab(slab, spx, typed))
            tag = "".join(str(x) for x in f.hkl).replace("-", "m")
            e_s = _run_energy(ts, Path(folder) / f"slice_{tag}_{k + 1}", threads=threads, accel=accel) + e_yb
            e_slice = e_s / ns - (e_bulk_mol - e_latt)
            dip = 2.0 * math.pi * QQR2E * (mz / ns) ** 2 / v_mol
            out.append(Cut(c, ns, e_slice, e_latt - e_slice, dip))
            say(f"{f.label()} cut {k + 1} at {c:.2f} Å: E_slice {e_slice:.2f}, E_att {e_latt - e_slice:.2f} kcal/mol"
                + (f" (slab-dipole term {dip:.2f})" if dip > 0.005 else ""))
        rows[f.hkl] = out
    return cr1, {"e_latt": e_latt, "e_bulk_per_molecule": e_bulk_mol, "strain": strain, "cuts": rows, "notes": notes,
                 "lattice": lattice, "pressure_norm_atm": rx.get("pressure_norm_atm")}


def attachment(cr: cx.Crystal, typed, folder, max_index: int = MAX_INDEX, max_families: int = MAX_FAMILIES,
               d_fraction: float = D_FRACTION, threads: int = 4, accel: str = "omp", log=None,
               lattice: str = "relaxed") -> Morphology:
    """The attachment-energy habit (ADR-0048): BFDH's face families, on the force field's relaxed crystal (or, with
    ``lattice="measured"``, the CIF's cell with the positions minimised), each grown at |E_att| of its most stable cut
    (the smallest |E_att|, as HABIT); the other cuts listed in its notes."""
    faces0 = bfdh_faces(cr, max_index, max_families, d_fraction)
    cr1, rep = attachment_energies(cr, typed, faces0, folder, threads, accel, log, lattice)
    faces = []
    for f0 in faces0:
        cuts = rep["cuts"][f0.hkl]
        best = min(cuts, key=lambda c: abs(c.e_att))
        f = Face(f0.hkl, f0.members, d_spacing(cr1.cell, f0.hkl), f0.order, rate=abs(best.e_att))
        f.notes = [f"E_att {best.e_att:.2f} kcal/mol ({best.e_att * KCAL_TO_KJ:.1f} kJ/mol), E_slice "
                   f"{best.e_slice:.2f}, cut at {best.shift:.2f} Å of {len(cuts)}"]
        if best.dipole_term > 0.005:
            f.notes.append(f"polar slice: its dipole along the normal carries a depolarisation of 2π μ_n²/v = "
                           f"{best.dipole_term:.2f} kcal/mol per molecule, which E_att includes (an isolated slice "
                           "against the Ewald bulk)")
        f.notes += [f"other cut at {c.shift:.2f} Å: E_att {c.e_att:.2f}" for c in cuts if c is not best]
        if best.e_att >= 0:
            f.notes.append("E_att is not negative: this slice is held together more strongly than the crystal")
        faces.append(f)
    h = habit(cr1.cell, faces)
    notes = [f"E_latt {rep['e_latt']:.2f} kcal/mol ({rep['e_latt'] * KCAL_TO_KJ:.1f} kJ/mol) per molecule, "
             f"intermolecular, at the " + {"measured": "measured cell with minimised positions",
                                           "as-given": "measured structure as given",
                                           "relaxed": "relaxed geometry"}[lattice],
             *rep["notes"],
             f"pair cutoff {LATTICE_CUTOFF:g} Å without tail correction; PPPM {KSPACE_ACC:g}; each slice in a cell "
             f"{SLAB_FACTOR:g} × (thickness + {SLICE_VACUUM:g} Å) tall with the Yeh–Berkowitz dipole term"]
    m = Morphology(cr.name, cr.space_group(), "attachment energy (growth rate ∝ |E_att|)", faces, h, notes)
    m.extra = {"e_latt_kcal_mol": rep["e_latt"], "strain": rep["strain"], "lattice": lattice,
               "pressure_norm_atm": rep["pressure_norm_atm"],
               "cuts": {"".join(map(str, k)): [c.__dict__ for c in v] for k, v in rep["cuts"].items()}}
    return m
