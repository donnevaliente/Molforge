"""Iterative Boltzmann inversion with LAMMPS tables (ADR-0054 §1).

Reith, Pütz and Müller-Plathe 2003, J. Comput. Chem. 24, 1624: bonded potentials by Boltzmann inversion of the
target distributions (bond P(r)/r², angle P(θ)/sin θ, dihedral P(φ)); pair potentials started from the potential
of mean force −kT ln g(r) and refined, V_{i+1} = V_i + α kT ln(g_i / g_target), until the CG RDFs match. A linear
pressure ramp ΔV(r) = A (1 − r/r_c) (the same paper's correction) brings the pressure to the target, with
A = −0.1 kT sign(ΔP) min(1, |ΔP| / p_scale).

Units are LAMMPS ``real`` (kcal/mol, Å, fs, atm).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import distributions as D
from .mapping import Beads

KB = 0.0019872043    # kcal/mol/K


class IBIError(RuntimeError):
    pass


# --------------------------------------------------------------------------------------------------- smoothing
def smooth(y: np.ndarray, width: float = 1.5, periodic: bool = False) -> np.ndarray:
    """Gaussian smoothing over ``width`` bins (σ)."""
    if width <= 0:
        return y.copy()
    k = np.arange(-int(4 * width), int(4 * width) + 1)
    w = np.exp(-0.5 * (k / width) ** 2)
    w /= w.sum()
    if periodic:
        n = len(y)
        return np.array([np.dot(w, y[(i + k) % n]) for i in range(n)])
    pad = len(k) // 2
    yp = np.concatenate([np.full(pad, y[0]), y, np.full(pad, y[-1])])
    return np.convolve(yp, w, mode="valid")


def _inside(p: np.ndarray, frac: float = 1e-3) -> np.ndarray:
    """The contiguous range around the maximum where p > frac × max."""
    ok = p > frac * p.max()
    i = int(np.argmax(p))
    lo = i
    while lo > 0 and ok[lo - 1]:
        lo -= 1
    hi = i
    while hi < len(p) - 1 and ok[hi + 1]:
        hi += 1
    m = np.zeros(len(p), bool)
    m[lo:hi + 1] = True
    return m


def _confine(x: np.ndarray, v: np.ndarray, m: np.ndarray, kT: float) -> np.ndarray:
    """Outside the sampled range ``m``, continue ``v`` with a rising parabola: the edge slope (at least kT per
    range unit, outward), plus the curvature of a quadratic fitted to the sampled part (at least 2 kT/range²)."""
    xs, vs = x[m], v[m]
    span = max(xs[-1] - xs[0], 1e-6)
    c = 0.0
    if len(xs) >= 5:
        c = float(np.polyfit(xs, vs, 2)[0])
    c = max(c, 2.0 * kT / span ** 2)
    out = v.copy()
    lo, hi = np.flatnonzero(m)[[0, -1]]
    s_lo = (vs[min(2, len(vs) - 1)] - vs[0]) / max(xs[min(2, len(xs) - 1)] - xs[0], 1e-9)
    s_hi = (vs[-1] - vs[max(-3, -len(vs))]) / max(xs[-1] - xs[max(-3, -len(xs))], 1e-9)
    s_lo = min(s_lo, -kT / span)        # rising going left
    s_hi = max(s_hi, kT / span)         # rising going right
    d = x[:lo] - x[lo]
    out[:lo] = v[lo] + s_lo * d + c * d ** 2
    d = x[hi + 1:] - x[hi]
    out[hi + 1:] = v[hi] + s_hi * d + c * d ** 2
    return out


# --------------------------------------------------------------------------------------------------- potentials
def invert_bond(x, p, kT, width=1.5):
    j = np.maximum(x, 1e-6) ** 2
    q = smooth(p, width) / j
    m = _inside(q)
    v = np.full(len(x), np.nan)
    v[m] = -kT * np.log(q[m])
    v = _confine(x, np.where(m, v, 0.0), m, kT)
    return v - np.nanmin(v)


def invert_angle(x, p, kT, width=1.5):
    j = np.maximum(np.sin(np.radians(x)), 0.02)
    q = smooth(p, width) / j
    m = _inside(q)
    v = np.zeros(len(x))
    v[m] = -kT * np.log(q[m])
    v = _confine(x, v, m, kT)
    return v - v.min()


def invert_dihedral(x, p, kT, width=2.0, cap: float = 8.0):
    q = smooth(p, width, periodic=True)
    floor = q.max() * 1e-4
    v = -kT * np.log(np.maximum(q, floor))
    v = v - v.min()
    c = cap * kT
    return c * np.tanh(v / c)              # a smooth cap: no kink in the force


def pmf_pair(r, g, kT, rc, width=1.5, switch: float = 1.0):
    """−kT ln g(r), repulsive wall where g is unsampled, shifted to zero at r_c and switched off over the last
    ``switch`` Å."""
    gs = smooth(g, width)
    m = gs > 1e-3
    v = np.zeros(len(r))
    v[m] = -kT * np.log(gs[m])
    return tidy_pair(r, v, m, kT, rc, switch)


def tidy_pair(r, v, m, kT, rc, switch=1.0):
    """The wall (linear, at least 2 kT/Å) below the first sampled r, zero at r_c, and a cosine switch."""
    v = v.copy()
    first = int(np.flatnonzero(m)[0]) if m.any() else 0
    k = min(first + 3, len(r) - 1)
    slope = (v[k] - v[first]) / max(r[k] - r[first], 1e-9)
    slope = min(slope, -2.0 * kT)
    v[:first] = v[first] + slope * (r[:first] - r[first])
    v = v - v[-1]
    s = np.ones(len(r))
    z = (r > rc - switch)
    s[z] = 0.5 * (1 + np.cos(np.pi * (r[z] - (rc - switch)) / switch))
    return v * s


def force(x, v, periodic: bool = False):
    """−dV/dx by central differences; ``periodic`` wraps the ends (dihedral tables)."""
    if periodic:
        h = x[1] - x[0]
        return -(np.roll(v, -1) - np.roll(v, 1)) / (2 * h)
    return -np.gradient(v, x)


# --------------------------------------------------------------------------------------------------- tables
def write_table(path: Path, sections: dict[str, tuple], kind: str) -> None:
    """``sections``: keyword -> (x, energy). ``kind``: pair, bond, angle, dihedral."""
    lines = [f"# MolForge IBI tables ({kind})", ""]
    for key, (x, e) in sections.items():
        f = force(x, e, periodic=(kind == "dihedral"))       # −dE/dx per x unit: per Å, and per degree for angles and dihedrals (checked
                              # against angle_style harmonic and dihedral_style charmm, tests/test_cg.py)
        n = len(x)
        lines.append(key)
        if kind == "pair":
            lines.append(f"N {n} R {x[0]:.6f} {x[-1]:.6f}")
        elif kind == "dihedral":
            lines.append(f"N {n} DEGREES")
        else:
            lines.append(f"N {n}")
        lines.append("")
        for i in range(n):
            lines.append(f"{i + 1} {x[i]:.6f} {e[i]:.8e} {f[i]:.8e}")
        lines.append("")
    path.write_text("\n".join(lines), encoding="ascii")


def _kw(key: str) -> str:
    return key.replace("-", "_")


# --------------------------------------------------------------------------------------------------- data file
def write_data(path: Path, beads: Beads, topo: D.Topo, x: np.ndarray, L: np.ndarray, masses: np.ndarray,
               types: list[str]) -> dict:
    """A LAMMPS data file of the beads (atom_style molecular) in an orthogonal box [0, L)."""
    tid = {t: i + 1 for i, t in enumerate(types)}
    bk = sorted(set(topo.bond_keys))
    ak = sorted(set(topo.angle_keys))
    dk = sorted(set(topo.dihedral_keys))
    mass_t = {t: float(np.mean(masses[np.array(beads.types) == t])) for t in types}
    xw = np.mod(x, L)
    img = np.floor_divide(x, L).astype(int)
    out = ["MolForge CG beads", "", f"{beads.n} atoms", f"{len(topo.bonds)} bonds", f"{len(topo.angles)} angles",
           f"{len(topo.dihedrals)} dihedrals", "", f"{len(types)} atom types", f"{max(len(bk), 1)} bond types",
           f"{max(len(ak), 1)} angle types", f"{max(len(dk), 1)} dihedral types", "",
           f"0 {L[0]:.6f} xlo xhi", f"0 {L[1]:.6f} ylo yhi", f"0 {L[2]:.6f} zlo zhi", "", "Masses", ""]
    out += [f"{tid[t]} {mass_t[t]:.4f} # {t}" for t in types]
    out += ["", "Atoms # molecular", ""]
    for i in range(beads.n):
        out.append(f"{i + 1} {int(beads.mol[i])} {tid[beads.types[i]]} {xw[i, 0]:.5f} {xw[i, 1]:.5f} "
                   f"{xw[i, 2]:.5f} {img[i, 0]} {img[i, 1]} {img[i, 2]}")
    for title, idx, keys, kl in (("Bonds", topo.bonds, topo.bond_keys, bk), ("Angles", topo.angles, topo.angle_keys, ak),
                                 ("Dihedrals", topo.dihedrals, topo.dihedral_keys, dk)):
        if not len(idx):
            continue
        out += ["", title, ""]
        for n, (row, k) in enumerate(zip(idx.tolist(), keys)):
            out.append(f"{n + 1} {kl.index(k) + 1} " + " ".join(str(a + 1) for a in row))
    path.write_text("\n".join(out) + "\n", encoding="ascii")
    return {"types": types, "bond_keys": bk, "angle_keys": ak, "dihedral_keys": dk, "masses": mass_t}


# --------------------------------------------------------------------------------------------------- settings
@dataclass
class Settings:
    T: float = 450.0
    rc: float = 15.0
    dt_fs: float = 2.0                  # 4 fs heats the PS 2:1 melt (NVE drift 88 kcal/mol in 80 ps)
    dihedral_cut_deg: float = 160.0     # dihedrals switched off as a bond angle goes from this to 180°
    equil_ps: float = 20.0
    run_ps: float = 200.0
    dump_ps: float = 0.5
    iterations: int = 20
    alpha: float = 0.3                  # damped: α = 1 made the PS 2:1 A–A RDF swing between iterations
    max_step_kT: float = 1.0            # the pair update is clipped to ± this per iteration
    pressure_from: int = 4              # pressure correction from this iteration on
    p_target_atm: float = 1.0
    p_scale_atm: float = 3000.0
    p_correct: bool = True
    dihedrals: bool = True
    bonded_iterate: bool = False        # refine the bonded potentials too (off: Boltzmann inversion only)
    seed: int = 4928
    pair_points: int = 1500
    cores: int = 1
    tol_rdf: float = 0.02               # stop when every RDF's RMS error is below this and |P − P_target| < tol_p
    tol_p_atm: float = 100.0
    fixed_density: bool = False         # the ramp matches S_NN on the lowest k (compressibility), not the pressure:
    #                                     a model for runs at the atomistic density only (ADR-0054)
    s0_target: float | None = None      # the bead-mapped atomistic S_NN there (set by the workflow)
    tol_s0: float = 0.15                # fixed density: converged when |S0/S0_target − 1| is below this

    def to_json(self):
        return dict(self.__dict__)


@dataclass
class State:
    pair: dict = field(default_factory=dict)        # key -> (r, V)
    bond: dict = field(default_factory=dict)
    angle: dict = field(default_factory=dict)
    dihedral: dict = field(default_factory=dict)


def initial(target: D.Dist, s: Settings) -> State:
    kT = KB * s.T
    st = State()
    for k, (x, p) in target.bonds.items():
        st.bond[k] = (x, invert_bond(x, p, kT))
    for k, (x, p) in target.angles.items():
        st.angle[k] = (x, invert_angle(x, p, kT))
    if s.dihedrals:
        for k, (x, p) in target.dihedrals.items():
            st.dihedral[k] = (x, invert_dihedral(x, p, kT))
    for k, (r, g) in target.rdf.items():
        st.pair[k] = (r, pmf_pair(r, g, kT, s.rc))
    return st


def _pair_grid(r, v, s: Settings):
    rr = np.linspace(max(r[0], 0.5), s.rc, s.pair_points)
    return rr, np.interp(rr, r, v)


def _bond_grid(x, v):
    m = (x > 0.2)
    return x[m], v[m]


def _angle_grid(x, v):
    """LAMMPS wants angle tables from 0 to 180° inclusive: the potential on 181 points, the ends extrapolated
    linearly from the bin centres."""
    xx = np.linspace(0.0, 180.0, 181)
    vv = np.interp(xx, x, v)
    for end, a, b in ((0, 0, 1), (-1, -1, -2)):
        slope = (v[b] - v[a]) / (x[b] - x[a])
        vv[end] = v[a] + slope * (xx[end] - x[a])
    return xx, vv


def write_inputs(folder: Path, beads: Beads, topo: D.Topo, x0, L, masses, st: State, s: Settings,
                 npt_atm: float | None = None) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    types = beads.type_names()
    meta = write_data(folder / "cg.data", beads, topo, x0, L, masses, types)
    write_table(folder / "pair.table", {_kw(k): _pair_grid(*st.pair[k], s) for k in st.pair}, "pair")
    if st.bond:
        write_table(folder / "bond.table", {_kw(k): _bond_grid(*st.bond[k]) for k in meta["bond_keys"]}, "bond")
    if st.angle:
        write_table(folder / "angle.table", {_kw(k): _angle_grid(*st.angle[k]) for k in meta["angle_keys"]}, "angle")
    use_dih = bool(st.dihedral) and bool(meta["dihedral_keys"])
    if use_dih:
        dt = {}
        for k in meta["dihedral_keys"]:
            xx, vv = st.dihedral[k]
            dt[_kw(k)] = (xx, vv)
        write_table(folder / "dihedral.table", dt, "dihedral")
    tid = {t: i + 1 for i, t in enumerate(types)}
    steps_eq = int(round(s.equil_ps * 1000 / s.dt_fs))
    steps = int(round(s.run_ps * 1000 / s.dt_fs))
    every = max(1, int(round(s.dump_ps * 1000 / s.dt_fs)))
    nb = len(next(iter(st.bond.values()))[0]) if st.bond else 1000
    na = 181
    nd = len(next(iter(st.dihedral.values()))[0]) if use_dih else 180
    lines = ["# MolForge CG run (IBI, ADR-0054)", "units real", "atom_style molecular", "boundary p p p",
             f"pair_style table linear {s.pair_points}",
             f"bond_style table linear {nb}" if st.bond else "bond_style zero",
             f"angle_style table linear {na}" if st.angle else "angle_style zero",
             (f"dihedral_style table/cut linear {nd}" if use_dih else "dihedral_style zero"),
             "special_bonds lj 0.0 0.0 1.0", "read_data cg.data"]
    for k in st.pair:
        a, b = k.split("-")
        i, j = sorted((tid[a], tid[b]))
        lines.append(f"pair_coeff {i} {j} pair.table {_kw(k)} {s.rc}")
    for n, k in enumerate(meta["bond_keys"]):
        lines.append(f"bond_coeff {n + 1} bond.table {_kw(k)}")
    for n, k in enumerate(meta["angle_keys"]):
        lines.append(f"angle_coeff {n + 1} angle.table {_kw(k)}")
    if use_dih:
        for n, k in enumerate(meta["dihedral_keys"]):
            # LAMMPS's dihedral_style table/cut: the dihedral fades out as either bond angle nears 180°,
            # where its forces are singular; a plain table drifts by hundreds of kcal/mol in 20 ps of NVE
            lines.append(f"dihedral_coeff {n + 1} aat 1.0 {s.dihedral_cut_deg} 180 dihedral.table {_kw(k)}")
    elif meta["dihedral_keys"]:
        lines.append("dihedral_coeff * ")
    lines += ["neighbor 2.0 bin", "neigh_modify delay 0 every 1 check yes",
              f"timestep {s.dt_fs}", f"velocity all create {s.T} {s.seed} mom yes rot yes dist gaussian",
              "thermo_style custom step temp press pe ebond eangle edihed evdwl density vol", "thermo 250",
              "minimize 1e-6 1e-8 2000 20000", "reset_timestep 0",
              f"fix t all langevin {s.T} {s.T} {100 * s.dt_fs} {s.seed + 1}",
              (f"fix n all nph iso {npt_atm} {npt_atm} {1000 * s.dt_fs}" if npt_atm is not None else "fix n all nve"),
              f"run {steps_eq}", "reset_timestep 0",
              f"dump d all custom {every} cg.dump id type xu yu zu", "dump_modify d sort id",
              f"run {steps}"]
    (folder / "in.cg").write_text("\n".join(lines) + "\n", encoding="ascii")
    return meta


BEADS_PER_THREAD = 500     # 3 threads on 400–600 beads ran at 133–147 % CPU: more only adds waiting


def threads_for(data: Path, cores: int) -> int:
    """OpenMP threads for a CG run: at most ``cores``, and one per BEADS_PER_THREAD beads."""
    n = 0
    try:
        with open(data) as f:
            for line in f:
                if line.strip().endswith(" atoms"):
                    n = int(line.split()[0])
                    break
    except OSError:
        return max(1, cores)
    return max(1, min(int(cores), n // BEADS_PER_THREAD if n else cores))


def run_lammps(folder: Path, s: Settings, lmp: Path | None = None, timeout: float = 7200) -> None:
    from .. import tools
    exe = Path(lmp) if lmp else tools.lammps().require()
    cmd = [str(exe), "-in", "in.cg", "-log", "log.lammps", "-screen", "none"]
    import os
    env = dict(os.environ)
    threads = threads_for(folder / "cg.data", s.cores)
    if threads > 1:
        # OpenMP threads: the local LAMMPS builds (Windows, conda-forge) are serial-MPI with the OPENMP package;
        # styles without an /omp version run unthreaded. Passive waiting: threads that busy-wait at every step
        # took the cores of other runs on a shared PC (a 120-bead run on 5 threads used a quarter of one core
        # and slowed a 600-bead run tenfold).
        cmd += ["-sf", "omp", "-pk", "omp", str(threads)]
        env["OMP_NUM_THREADS"] = str(threads)
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    r = tools.run(cmd, cwd=folder, env=env, timeout=timeout)       # not power-throttled, kept awake
    log = (folder / "log.lammps").read_text(errors="replace") if (folder / "log.lammps").exists() else ""
    if r.returncode != 0 or "ERROR" in log:
        err = [ln for ln in log.splitlines() if "ERROR" in ln] or [r.stderr[-500:]]
        raise IBIError(f"LAMMPS failed in {folder}: {err[0]}")


def read_cg_dump(path: Path):
    """Yield (timestep, positions (n, 3) unwrapped, box lengths) from a ``dump custom id type xu yu zu``."""
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                ts = int(f.readline())
                f.readline()
                n = int(f.readline())
                f.readline()
                L = np.array([float(f.readline().split()[1]) - 0 for _ in range(3)])
                f.readline()
                a = np.loadtxt([f.readline() for _ in range(n)])
                yield ts, a[np.argsort(a[:, 0]), 2:5], L


def _box_lo_hi(path: Path):
    with open(path) as f:
        for line in f:
            if line.startswith("ITEM: BOX BOUNDS"):
                return [tuple(map(float, f.readline().split()[:2])) for _ in range(3)]
    return None


def cg_distributions(folder: Path, beads: Beads, topo: D.Topo, grids: D.Grids) -> D.Dist:
    acc = D.Accumulator(beads, topo, grids)
    lohi = _box_lo_hi(folder / "cg.dump")
    L = np.array([b - a for a, b in lohi])
    for _ts, x, _ in read_cg_dump(folder / "cg.dump"):
        acc.add(x, L)
    return acc.result()


def _last_block(folder: Path):
    text = (folder / "log.lammps").read_text(errors="replace").splitlines()
    blocks, cur, head = [], None, None
    for ln in text:
        if ln.strip().startswith("Step ") and "Press" in ln:
            head = ln.split()
            cur = []
            blocks.append((head, cur))
            continue
        if cur is not None:
            parts = ln.split()
            if parts and parts[0].isdigit() and len(parts) == len(head):
                cur.append([float(v) for v in parts])
            elif parts and not parts[0].isdigit():
                cur = None
    head, rows = blocks[-1]
    return head, np.array(rows)


def mean_density(folder: Path) -> float:
    """The mean density (g/cm³) over the second half of the production run (an NPT run)."""
    head, a = _last_block(folder)
    return float(a[len(a) // 2:, head.index("Density")].mean())


def mean_pressure(folder: Path) -> float:
    """The mean pressure of the production run (the last thermo block of log.lammps)."""
    text = (folder / "log.lammps").read_text(errors="replace").splitlines()
    blocks, cur, head = [], None, None
    for ln in text:
        if ln.strip().startswith("Step ") and "Press" in ln:
            head = ln.split()
            cur = []
            blocks.append(cur)
            continue
        if cur is not None:
            parts = ln.split()
            if parts and parts[0].isdigit() and len(parts) == len(head):
                cur.append([float(v) for v in parts])
            elif parts and not parts[0].isdigit():
                cur = None
    last = np.array(blocks[-1])
    return float(last[len(last) // 5:, head.index("Press")].mean())


# --------------------------------------------------------------------------------------------------- update
def pressure_response(hist: list[dict], s: Settings, last: int = 4) -> float | None:
    """The pressure's measured response to the ramp, atm per kcal/mol of A: (P_i − P_(i−1)) / A_(i−1) over the
    last few iterations whose step carried a ramp, the median of those that rise with A (a repulsive ramp raises
    P). The pair update moves P too, so single estimates are noisy. None until there is one."""
    ks = []
    for a, b in zip(hist[:-1], hist[1:]):
        A = a.get("pressure_ramp", 0.0)
        if b["iteration"] == a["iteration"] + 1 and abs(A) > 1e-9:
            ks.append((b["pressure_atm"] - a["pressure_atm"]) / A)
    ks = [k for k in ks[-last:] if k > 0]
    return float(np.median(ks)) if ks else None


def kappa_response(hist: list[dict], last: int = 4) -> float | None:
    """S_NN's measured response to the long-range ramp, per kcal/mol of A: (S0_i − S0_(i−1)) / A_(i−1), the median
    of those that fall with A (a repulsive tail makes density fluctuations cost more). None until there is one."""
    ks = []
    for a, b in zip(hist[:-1], hist[1:]):
        A = a.get("kappa_ramp", 0.0)
        if b["iteration"] == a["iteration"] + 1 and abs(A) > 1e-9 and a.get("s0") and b.get("s0"):
            ks.append((b["s0"] - a["s0"]) / A)
    ks = [k for k in ks[-last:] if k < 0]
    return float(np.median(ks)) if ks else None


def update(st: State, target: D.Dist, cg: D.Dist, s: Settings, pressure: float | None, it: int,
           response: float | None = None, s0: float | None = None, k_response: float | None = None) -> dict:
    """One IBI step in place; returns what was done. With ``response`` (atm per kcal/mol, from
    :func:`pressure_response`) the ramp is sized to remove 70 % of the pressure error; without it, Reith's
    A = −0.1 kT sign(ΔP) min(1, |ΔP| / p_scale). Either way |A| ≤ 0.1 kT."""
    kT = KB * s.T
    info = {"pressure_ramp": 0.0}
    for k, (r, v) in st.pair.items():
        gt = target.rdf[k][1]
        gc = cg.rdf[k][1]
        m = (smooth(gt) > 1e-3) & (smooth(gc) > 1e-3)
        dv = np.zeros(len(r))
        dv[m] = s.alpha * kT * np.log(np.maximum(smooth(gc)[m], 1e-6) / np.maximum(smooth(gt)[m], 1e-6))
        dv = np.clip(smooth(dv, 2.0), -s.max_step_kT * kT, s.max_step_kT * kT)
        st.pair[k] = (r, tidy_pair(r, v + dv, m | (v != 0), kT, s.rc))
    if s.fixed_density and s.s0_target and s0 and it >= s.pressure_from:
        # Kirkwood–Buff IBI in spirit (Ganguly et al. 2012): the long-range tail of g(r) − 1 sets S(q → 0); the
        # ramp shapes that tail towards the atomistic S_NN instead of towards a pressure
        if k_response:
            A = float(np.clip(-0.7 * (s0 - s.s0_target) / k_response, -0.1 * kT, 0.1 * kT))
            info["kappa_response"] = k_response
        else:
            A = 0.05 * kT * float(np.clip(math.log(s0 / s.s0_target), -1.0, 1.0))
        for k, (r, v) in st.pair.items():
            st.pair[k] = (r, v + A * (1 - r / s.rc) * (r < s.rc))
        info["kappa_ramp"] = A
        info["s0_rel_error"] = s0 / s.s0_target - 1
    elif s.p_correct and not s.fixed_density and pressure is not None and it >= s.pressure_from:
        dp = pressure - s.p_target_atm
        if response:
            A = float(np.clip(-0.7 * dp / response, -0.1 * kT, 0.1 * kT))
            info["pressure_response"] = response
        else:
            A = -0.1 * kT * math.copysign(1.0, dp) * min(1.0, abs(dp) / s.p_scale_atm)
        for k, (r, v) in st.pair.items():
            st.pair[k] = (r, v + A * (1 - r / s.rc) * (r < s.rc))
        info["pressure_ramp"] = A
    if s.bonded_iterate:
        for kind, tk, cgk, J in (("bond", target.bonds, cg.bonds, "r2"), ("angle", target.angles, cg.angles, "sin")):
            for k, (x, v) in getattr(st, kind).items():
                pt, pc = smooth(tk[k][1]), smooth(cgk[k][1])
                m = (pt > 1e-3 * pt.max()) & (pc > 1e-3 * pc.max())
                dv = np.zeros(len(x))
                dv[m] = 0.5 * kT * np.log(pc[m] / pt[m])
                getattr(st, kind)[k] = (x, v + smooth(dv, 2.0))
    return info


def report(target: D.Dist, cg: D.Dist) -> dict:
    out = {"rdf_rms": {}, "bond_overlap": {}, "angle_overlap": {}, "dihedral_overlap": {}}
    for k in target.rdf:
        out["rdf_rms"][k] = D.rdf_error(target.rdf[k], cg.rdf[k])
    for kind, name in (("bonds", "bond_overlap"), ("angles", "angle_overlap"), ("dihedrals", "dihedral_overlap")):
        for k in getattr(target, kind):
            if k in getattr(cg, kind):
                out[name][k] = D.overlap(getattr(target, kind)[k], getattr(cg, kind)[k])
    return out


def save_state(path: Path, st: State) -> None:
    def pack(d):
        return {k: [v[0].tolist(), v[1].tolist()] for k, v in d.items()}
    path.write_text(json.dumps({"pair": pack(st.pair), "bond": pack(st.bond), "angle": pack(st.angle),
                                "dihedral": pack(st.dihedral)}), encoding="utf-8")


def load_state(path: Path) -> State:
    d = json.loads(path.read_text(encoding="utf-8"))

    def unpack(x):
        return {k: (np.asarray(v[0]), np.asarray(v[1])) for k, v in x.items()}
    return State(unpack(d["pair"]), unpack(d["bond"]), unpack(d["angle"]), unpack(d["dihedral"]))


# --------------------------------------------------------------------------------------------------- the loop
def start_positions(beads: Beads, x: np.ndarray, L_from: np.ndarray, L_to: np.ndarray) -> np.ndarray:
    """Bead positions scaled affinely from one box to another (a few % at most: the target's mean volume). Bonds
    are taken by minimum image in LAMMPS, so wrapped beads of a network are fine."""
    f = np.asarray(L_to, float) / np.asarray(L_from, float)
    return np.mod(np.asarray(x, float), L_from) * f


def run(folder: Path, beads: Beads, target: D.Dist, x0: np.ndarray, L0: np.ndarray, masses: np.ndarray,
        s: Settings, grids: D.Grids | None = None, say=print, lmp: Path | None = None, state: State | None = None,
        first: int = 0) -> dict:
    """IBI iterations in ``folder/it000``, ``it001``, …; the potentials of each in ``state.json``, the scores in
    ``ibi.json``. Stops at ``s.iterations`` or when the RDFs and pressure are within tolerance."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    grids = grids or D.Grids(rdf=(0.0, s.rc, 0.05))
    topo = D.topology(beads, dihedrals=s.dihedrals)
    L = np.full(3, target.volume ** (1 / 3))
    x = start_positions(beads, x0, L0, L)
    st = state or initial(target, s)
    hist = []
    hpath = folder / "ibi.json"
    if first and hpath.exists():
        hist = json.loads(hpath.read_text(encoding="utf-8"))["iterations"][:first]
    for it in range(first, s.iterations):
        d = folder / f"it{it:03d}"
        write_inputs(d, beads, topo, x, L, masses, st, s)
        save_state(d / "state.json", st)
        run_lammps(d, s, lmp)
        cg = cg_distributions(d, beads, topo, grids)
        p = mean_pressure(d)
        rep = report(target, cg)
        worst = max(rep["rdf_rms"].values())
        s0 = None
        if s.fixed_density and s.s0_target:
            from .saxs import s_lowest
            lohi = _box_lo_hi(d / "cg.dump")
            Lb = np.array([b - a for a, b in lohi])
            s0 = s_lowest((xx, Lb) for _t, xx, _ in read_cg_dump(d / "cg.dump"))["S0"]
            rep["s0"] = s0
        say(f"  IBI {it:3d}: P {p:8.1f} atm, RDF RMS " + ", ".join(f"{k} {v:.3f}" for k, v in rep["rdf_rms"].items())
            + "; bonds " + ", ".join(f"{k} {v:.3f}" for k, v in rep["bond_overlap"].items())
            + "; angles " + ", ".join(f"{k} {v:.3f}" for k, v in rep["angle_overlap"].items())
            + (f"; S0 {s0:.4f} (target {s.s0_target:.4f})" if s0 is not None else ""))
        now = {"iteration": it, "pressure_atm": p, "s0": s0}
        info = update(st, target, cg, s, p, it,
                      response=pressure_response(hist + [now], s), s0=s0,
                      k_response=kappa_response(hist + [now]) if s.fixed_density else None)
        save_state(d / "next_state.json", st)          # what the next iteration starts from (resuming)
        hist.append({"iteration": it, "pressure_atm": p, **rep, **info})
        hpath.write_text(json.dumps({"settings": s.to_json(), "iterations": hist}, indent=1), encoding="utf-8")
        (d / "cg_dist.json").write_text(json.dumps(cg.to_json()), encoding="utf-8")
        if s.fixed_density:
            done = s0 is not None and abs(s0 / s.s0_target - 1) < s.tol_s0
        else:
            done = abs(p - s.p_target_atm) < s.tol_p_atm
        if worst < s.tol_rdf and done and it >= s.pressure_from:
            say(f"  converged at iteration {it}")
            break
    best = best_iteration(hist, s)
    if best is not None and (folder / f"it{best:03d}" / "state.json").exists():
        # the potentials that were measured, not the update after the last run (never run, possibly worse)
        save_state(folder / "final_state.json", load_state(folder / f"it{best:03d}" / "state.json"))
        say(f"  final potentials: iteration {best} (P {hist_p(hist, best):.0f} atm)")
    else:
        save_state(folder / "final_state.json", st)
    data = json.loads(hpath.read_text(encoding="utf-8")) if hpath.exists() else {"iterations": hist}
    data["final_iteration"] = best
    hpath.write_text(json.dumps(data, indent=1), encoding="utf-8")
    return {"iterations": hist, "folder": str(folder), "final_iteration": best}


def hist_p(hist: list[dict], it: int) -> float:
    return next(h["pressure_atm"] for h in hist if h["iteration"] == it)


def best_iteration(hist: list[dict], s: Settings) -> int | None:
    """The iteration whose measured potentials to keep, among those with the pressure correction on: every RDF
    within its limit, and of those the one nearest the target pressure.

    Each RDF's limit is tol_rdf, or 1.5× the best that RDF reached in any of these iterations if that is larger: a
    pair too sparse to reach tol_rdf (the 9 crosslinker beads of a small network give an RDF that never gets below
    0.3) can't then make every iteration fail and leave the choice to the RDFs alone, whatever the pressure. A
    fixed-density model keeps the one nearest the target S_NN instead, its relative error limited the same way."""
    if not hist:
        return None
    cand = [h for h in hist if h["iteration"] >= s.pressure_from and h.get("rdf_rms")] or \
        [h for h in hist if h.get("rdf_rms")]
    if s.fixed_density:                                  # only iterations whose S_NN was measured (a fit started
        measured = [h for h in cand if h.get("s0")]      # --from a pressure fit inherits iterations without it)
        cand = measured or cand
    if not cand:
        return None
    keys = set().union(*(h["rdf_rms"] for h in cand))
    limit = {k: max(s.tol_rdf, 1.5 * min(h["rdf_rms"][k] for h in cand if k in h["rdf_rms"])) for k in keys}

    s0s = [abs(h["s0"] / s.s0_target - 1) for h in cand if h.get("s0") and s.s0_target and s.fixed_density]
    s0_limit = max(s.tol_s0, 1.5 * min(s0s)) if s0s else None

    def ratio(h):
        r = max(h["rdf_rms"][k] / limit[k] for k in h["rdf_rms"])
        if s0_limit and h.get("s0"):
            r = max(r, abs(h["s0"] / s.s0_target - 1) / s0_limit)
        return r
    ok = [h for h in cand if ratio(h) <= 1.0]
    if ok and s.fixed_density and s.s0_target:
        return min(ok, key=lambda h: abs((h.get("s0") or np.inf) / s.s0_target - 1))["iteration"]
    if ok:
        return min(ok, key=lambda h: abs(h["pressure_atm"] - s.p_target_atm))["iteration"]
    return min(cand, key=ratio)["iteration"]
