"""Dissipative particle dynamics for blends (ADR-0054 §4).

Groot and Warren 1997 (J. Chem. Phys. 107, 4423): soft beads with the conservative force a_ij (1 − r/r_c) r̂, a
dissipative and a random force (γ = 4.5, k_BT = 1), at the bead density ρ = 3 r_c⁻³. Like pairs a_ii = 25 k_BT/r_c
match water's compressibility at one water per bead; unlike pairs a_ij = a_ii + Δa with χ proportional to Δa.
MolForge measures that slope itself at ρ = 3 from the coexistence of a symmetric monomer mixture
(``slab_profile``) and uses the measured slope; GW_SLOPE below is Groot and Warren's Eq. 24, χ = (0.286 ± 0.002) Δa
at ρ = 3 for monomers (checked against the paper 2026-12-28). For chains of 2–10 beads (C = 2) their Eq. 27 gives
χ/Δa = 0.306 ± 0.003, about 7 % higher; they keep Eq. 24 as the mapping. Chains: harmonic springs F = −C r with C = 4 (Groot and Madden 1998, J. Chem.
Phys. 108, 8713), conservative pairs kept between bonded beads.

Mapping to a real blend: every bead stands for the same volume v_b; χ per bead = χ (v_b / V_ref) for a χ quoted at
reference volume V_ref; r_c = (ρ v_b)^(1/3); a chain of molar mass M is M / (ρ_mass N_A v_b) beads.

Units: LAMMPS ``lj`` (r_c = 1, k_BT = 1, bead mass 1).
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

NA = 6.02214076e23
RHO = 3.0
A_II = 25.0
GAMMA = 4.5
C_SPRING = 4.0
GW_SLOPE = 0.286          # χ per unit Δa at ρ = 3: Groot and Warren 1997, Eq. 24 (0.286 ± 0.002, monomers)
# Ghost cutoff for bonded runs. A zero-rest-length spring between soft beads stretches past r_c + skin now and
# then; on one processor LAMMPS then bonds to a far periodic image without an error and the run heats (T* ~2.5
# at C = 4, found 2026-12-26). At 4 r_c a stretch that long has a Boltzmann weight of exp(-32).
COMM_CUTOFF = 4.0
T_TOL = 0.05              # a run whose mean T* is off the target by more than this fraction is refused


class DPDError(ValueError):
    pass


@dataclass
class Component:
    name: str
    beads: int                 # beads per chain (1: a monomer liquid)
    fraction: float            # bead (volume) fraction


@dataclass
class Blend:
    components: list[Component]
    chi: dict = field(default_factory=dict)        # "A-B" -> χ per bead
    box: tuple = (20.0, 20.0, 20.0)                # r_c
    rho: float = RHO
    a_ii: float = A_II
    slope: float = GW_SLOPE
    T: float = 1.0
    dt: float = 0.04
    seed: int = 1
    slab: bool = False                             # start de-mixed in slabs along x (for coexistence)

    def a(self, i: int, j: int) -> float:
        if i == j:
            return self.a_ii
        a, b = self.components[i].name, self.components[j].name
        chi = self.chi.get(f"{a}-{b}", self.chi.get(f"{b}-{a}", 0.0))
        return self.a_ii + chi / self.slope

    def to_json(self):
        return asdict(self)


def chi_per_bead(chi: float, v_ref_cm3: float, v_bead_cm3: float) -> float:
    """χ quoted at reference volume V_ref, rescaled to one DPD bead of volume v_b (both cm³/mol)."""
    return chi * v_bead_cm3 / v_ref_cm3


def length_scale_A(v_bead_cm3: float, rho: float = RHO) -> float:
    """r_c in Å for beads of molar volume v_b (cm³/mol) at ρ beads per r_c³."""
    v_A3 = v_bead_cm3 / NA * 1e24
    return (rho * v_A3) ** (1 / 3)


def chain_beads(M: float, density_g_cm3: float, v_bead_cm3: float) -> int:
    """Beads for a chain of molar mass M (g/mol) of a polymer at the given density."""
    return max(1, int(round(M / density_g_cm3 / v_bead_cm3)))


# --------------------------------------------------------------------------------------------------- build
MAX_BEADS = 20_000_000


def build(out: Path, blend: Blend) -> dict:
    """Bead positions (random-walk chains of bond 0.9 r_c, or slabs), bonds and types; writes dpd.data and in.dpd."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    L = np.array(blend.box, float)
    n_tot = int(round(blend.rho * L.prod()))
    if n_tot > MAX_BEADS:
        raise DPDError(f"a box of {L[0]:g} × {L[1]:g} × {L[2]:g} r_c holds {n_tot:,} beads, more than the "
                       f"{MAX_BEADS:,} MolForge builds; use a smaller --box")
    fr = np.array([c.fraction for c in blend.components], float)
    if fr.min() < 0 or abs(fr.sum() - 1) > 1e-6:
        raise DPDError("the bead fractions must be ≥ 0 and add up to 1")
    rng = np.random.default_rng(blend.seed)
    x, types, mol, bonds = [], [], [], []
    m = 0
    counts = []
    for k, c in enumerate(blend.components):
        nchains = int(round(fr[k] * n_tot / c.beads))
        counts.append(nchains * c.beads)
        for _ in range(nchains):
            m += 1
            if blend.slab:
                lo = L[0] * fr[:k].sum()
                start = np.array([lo + rng.random() * L[0] * fr[k], rng.random() * L[1], rng.random() * L[2]])
            else:
                start = rng.random(3) * L
            p = start
            first = len(x)
            for b in range(c.beads):
                if b:
                    d = rng.normal(size=3)
                    p = p + 0.9 * d / np.linalg.norm(d)
                    bonds.append((len(x) - 1, len(x)))
                if blend.slab:                       # keep a chain inside its slab along x
                    lo, w = L[0] * fr[:k].sum(), L[0] * fr[k]
                    p = p.copy()
                    p[0] = lo + np.mod(p[0] - lo, w) if w > 0 else p[0]
                x.append(p)
                types.append(k + 1)
                mol.append(m)
            del first
    x = np.array(x)
    img = np.floor_divide(x, L).astype(int)
    xw = x - img * L
    nt = len(blend.components)
    lines = ["MolForge DPD", "", f"{len(x)} atoms", f"{len(bonds)} bonds", "", f"{nt} atom types", "1 bond types", "",
             f"0 {L[0]} xlo xhi", f"0 {L[1]} ylo yhi", f"0 {L[2]} zlo zhi", "", "Masses", ""]
    lines += [f"{k + 1} 1.0" for k in range(nt)]
    lines += ["", "Atoms # molecular", ""]
    lines += [f"{i + 1} {mol[i]} {types[i]} {xw[i, 0]:.5f} {xw[i, 1]:.5f} {xw[i, 2]:.5f} {img[i, 0]} {img[i, 1]} "
              f"{img[i, 2]}" for i in range(len(x))]
    if bonds:
        lines += ["", "Bonds", ""]
        lines += [f"{n + 1} 1 {a + 1} {b + 1}" for n, (a, b) in enumerate(bonds)]
    (out / "dpd.data").write_text("\n".join(lines) + "\n", encoding="ascii")
    rec = {"blend": blend.to_json(), "beads": int(len(x)), "chains": m, "counts": counts,
           "a": [[blend.a(i, j) for j in range(nt)] for i in range(nt)]}
    (out / "dpd.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec


def write_input(out: Path, steps: int, dump_every: int, equil: int = 0) -> None:
    out = Path(out)
    rec = json.loads((out / "dpd.json").read_text(encoding="utf-8"))
    b = rec["blend"]
    nt = len(b["components"])
    bonded = any(int(c["beads"]) > 1 for c in b["components"])
    comm = f"comm_modify vel yes cutoff {COMM_CUTOFF}" if bonded else "comm_modify vel yes"
    lines = ["# MolForge DPD (Groot and Warren 1997)", "units lj", "atom_style molecular", "boundary p p p",
             comm, f"pair_style dpd {b['T']} 1.0 {b['seed'] + 7}", "bond_style harmonic",
             "special_bonds lj 1.0 1.0 1.0", "read_data dpd.data"]
    for i in range(nt):
        for j in range(i, nt):
            lines.append(f"pair_coeff {i + 1} {j + 1} {rec['a'][i][j]:.4f} {GAMMA} 1.0")
    # harmonic: E = K r², F = 2K r, so K = C/2 for Groot–Madden springs of zero rest length
    lines += [f"bond_coeff 1 {C_SPRING / 2} 0.0", "neighbor 0.3 bin", "neigh_modify delay 0 every 1 check yes",
              f"timestep {b['dt']}", f"velocity all create {b['T']} {b['seed'] + 3} mom yes rot no",
              "fix n all nve", "thermo_style custom step temp press pe", "thermo 1000"]
    if equil:
        lines += [f"run {equil}", "reset_timestep 0"]
    lines += [f"dump d all custom {dump_every} dpd.dump id mol type xu yu zu", "dump_modify d sort id",
              f"run {steps}"]
    (out / "in.dpd").write_text("\n".join(lines) + "\n", encoding="ascii")


def run(out: Path, cores: int = 1, timeout: float = 7 * 24 * 3600) -> None:
    import os

    from .. import tools
    out = Path(out)
    exe = tools.lammps().require()
    cmd = [str(exe), "-in", "in.dpd", "-log", "log.lammps", "-screen", "none"]
    env = dict(os.environ)
    if cores > 1:
        cmd += ["-sf", "omp", "-pk", "omp", str(cores)]
        env["OMP_NUM_THREADS"] = str(cores)
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    r = tools.run(cmd, cwd=out, env=env, timeout=timeout)
    log = (out / "log.lammps").read_text(errors="replace") if (out / "log.lammps").exists() else ""
    if r.returncode != 0 or "ERROR" in log:
        err = [ln for ln in log.splitlines() if "ERROR" in ln] or [r.stderr[-500:]]
        raise DPDError(f"LAMMPS failed in {out}: {err[0]}")
    check_temperature(out)


def thermo_temperatures(log: str) -> list[float]:
    """T* from the thermo rows of the last run in a LAMMPS log (columns step temp press pe)."""
    rows: list[float] = []
    on = False
    for ln in log.splitlines():
        p = ln.split()
        if p[:2] == ["Step", "Temp"]:
            rows, on = [], True
            continue
        if on:
            try:
                rows.append(float(p[1]))
                int(p[0])
            except (ValueError, IndexError):
                on = False
    return rows


def check_temperature(out: Path) -> dict:
    """Refuse a run whose mean T* (second half of the production run) is off the target by more than T_TOL."""
    out = Path(out)
    target = json.loads((out / "dpd.json").read_text(encoding="utf-8"))["blend"]["T"]
    t = thermo_temperatures((out / "log.lammps").read_text(errors="replace"))
    if len(t) < 2:
        raise DPDError(f"{out}: no thermo rows in log.lammps to check the temperature")
    mean = float(np.mean(t[len(t) // 2:]))
    if abs(mean - target) > T_TOL * target:
        raise DPDError(f"{out}: the run's mean T* is {mean:.3f}, not {target} (more than {T_TOL:.0%} off); "
                       "its structure is not at the set temperature and was not used")
    return {"T_mean": mean, "T_target": target}


# --------------------------------------------------------------------------------------------------- analysis
def frames(dump: Path):
    with open(dump) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                ts = int(f.readline())
                f.readline()
                n = int(f.readline())
                f.readline()
                lohi = [tuple(map(float, f.readline().split()[:2])) for _ in range(3)]
                f.readline()
                a = np.loadtxt([f.readline() for _ in range(n)])
                a = a[np.argsort(a[:, 0])]
                L = np.array([h - lo for lo, h in lohi])
                lo = np.array([lo for lo, _ in lohi])
                yield ts, a[:, 2].astype(int), np.mod(a[:, 3:6] - lo, L), L


def slab_profile(out: Path, start: float = 0.5, bins: int = 40) -> dict:
    """Composition of type 1 along x, averaged over frames after ``start`` × the run, each frame re-centred on its
    type-1 slab (the slab drifts). Bulk compositions are read in the middle third of each slab; χ follows from the
    Flory–Huggins coexistence of a symmetric monomer mixture, χ = ln((1 − φ)/φ) / (1 − 2φ)."""
    out = Path(out)
    fr = list(frames(out / "dpd.dump"))
    use = fr[int(len(fr) * start):] or fr[-1:]
    prof = np.zeros(bins)
    tot = np.zeros(bins)
    for _ts, t, x, L in use:
        a = t == 1
        # centre: the circular mean of type-1 x positions
        th = 2 * np.pi * x[a, 0] / L[0]
        c = (np.arctan2(np.sin(th).mean(), np.cos(th).mean()) / (2 * np.pi) * L[0]) % L[0]
        xs = np.mod(x[:, 0] - c + 0.5 * L[0], L[0])           # type-1 slab centred at L/2
        h1, _ = np.histogram(xs[a], bins, (0, L[0]))
        ha, _ = np.histogram(xs, bins, (0, L[0]))
        prof += h1
        tot += ha
    phi = prof / np.maximum(tot, 1)
    q = bins // 4
    mid = bins // 2
    inside = phi[mid - q // 2: mid + q // 2 + 1].mean()            # middle of the type-1 slab
    outside = np.concatenate([phi[: q // 2 + 1], phi[-(q // 2 + 1):]]).mean()   # middle of the other slab
    p = 0.5 * (outside + (1 - inside))                               # minority fraction, both slabs averaged
    chi = math.log((1 - p) / p) / (1 - 2 * p) if 0 < p < 0.5 else float("nan")
    return {"phi_profile": phi.tolist(), "phi_A_in_B": float(outside), "phi_B_in_A": float(1 - inside),
            "phi_minority": float(p), "chi_from_coexistence": chi, "frames": len(use)}


def structure_factor(out: Path, grid: int = 32, start: float = 0.5) -> dict:
    """The composition structure factor S(q) of type 1 against the rest (a grid FFT), shell-averaged, and the
    domain size 2π/⟨q⟩ from its first moment, for frames after ``start`` × the run."""
    out = Path(out)
    fr = list(frames(out / "dpd.dump"))
    use = fr[int(len(fr) * start):] or fr[-1:]
    acc = None
    for _ts, t, x, L in use:
        idx = np.floor(x / L * grid).astype(int) % grid
        rho1 = np.zeros((grid,) * 3)
        rho = np.zeros((grid,) * 3)
        np.add.at(rho1, tuple(idx[t == 1].T), 1)
        np.add.at(rho, tuple(idx.T), 1)
        phi = rho1 - rho * (t == 1).mean()
        s = np.abs(np.fft.fftn(phi)) ** 2 / len(t)
        acc = s if acc is None else acc + s
        Lb = L
    acc /= len(use)
    k = np.fft.fftfreq(grid, d=1.0 / grid)
    kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    q = 2 * np.pi * np.sqrt((kx / Lb[0]) ** 2 + (ky / Lb[1]) ** 2 + (kz / Lb[2]) ** 2)
    qmax = np.pi * grid / Lb.max() * 0.5
    edges = np.linspace(0, qmax, 31)
    which = np.digitize(q.ravel(), edges) - 1
    ok = (which >= 0) & (which < 30) & (q.ravel() > 0)
    sq = np.bincount(which[ok], weights=acc.ravel()[ok], minlength=30) / np.maximum(
        np.bincount(which[ok], minlength=30), 1)
    qc = 0.5 * (edges[1:] + edges[:-1])
    cnt = np.bincount(which[ok], minlength=30)
    qm = np.bincount(which[ok], weights=q.ravel()[ok], minlength=30) / np.maximum(cnt, 1)   # mean |q| per shell
    w = sq * (qc > 0)
    q1 = float((qc * w).sum() / w.sum()) if w.sum() > 0 else float("nan")
    return {"q": qc.tolist(), "S": sq.tolist(), "q_shell": qm.tolist(), "modes": cnt.tolist(), "q_mean": q1, "domain_rc": 2 * np.pi / q1 if q1 else None,
            "frames": len(use)}


# --------------------------------------------------------------------------------------------------- blends
def debye(x):
    """The Debye function g_D(x) = 2(x − 1 + e^−x)/x² of a Gaussian chain, x = q²Rg²."""
    x = np.asarray(x, float)
    small = x < 1e-6
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x / 3, 2 * (xs - 1 + np.exp(-xs)) / xs ** 2)


def chain_rg2(out: Path, start: float = 0.5) -> list[float]:
    """Mean Rg² of each component's chains (r_c²) over frames after ``start`` × the run. Chains are contiguous in
    atom id, component by component, as ``build`` writes them; each is made whole along its bonds."""
    out = Path(out)
    rec = json.loads((out / "dpd.json").read_text(encoding="utf-8"))
    comps = rec["blend"]["components"]
    fr = list(frames(out / "dpd.dump"))
    use = fr[int(len(fr) * start):] or fr[-1:]
    counts = rec.get("counts") or [None] * len(comps)
    acc = [[] for _ in comps]
    for _ts, t, x, L in use:
        lo = 0
        for k, c in enumerate(comps):
            n = int(c["beads"])
            m = counts[k] if counts[k] is not None else int((t == k + 1).sum())
            if n > 1 and m:
                xx = x[lo:lo + m].reshape(-1, n, 3)
                dv = np.diff(xx, axis=1)
                dv -= L * np.round(dv / L)
                xx = np.concatenate([xx[:, :1], xx[:, :1] + np.cumsum(dv, axis=1)], axis=1)
                acc[k].append(float(((xx - xx.mean(1, keepdims=True)) ** 2).sum(2).mean()))
            lo += m
    return [float(np.mean(a)) if a else 0.0 for a in acc]


def _whole_chains(x, L, n: int):
    """Positions of chains of n consecutive beads, each made whole along its bonds: (chains, n, 3)."""
    xx = x.reshape(-1, n, 3)
    dv = np.diff(xx, axis=1)
    dv -= L * np.round(dv / L)
    return np.concatenate([xx[:, :1], xx[:, :1] + np.cumsum(dv, axis=1)], axis=1)


def chain_diffusion(out: Path) -> dict:
    """Centre-of-mass diffusion of whole chains over every frame of the run (all components together), and the
    chain diffusion time Rg²/D that sets how fast a blend can de-mix. D comes from a line through the origin of the
    MSD over lags from a tenth to half of the run; the MSD at each lag is reported beside it."""
    out = Path(out)
    rec = json.loads((out / "dpd.json").read_text(encoding="utf-8"))
    comps, dt = rec["blend"]["components"], float(rec["blend"]["dt"])
    counts = rec.get("counts") or [None] * len(comps)
    coms, taus, rg2 = [], [], []
    for ts, t, x, L in frames(out / "dpd.dump"):
        lo, c_all = 0, []
        for k, c in enumerate(comps):
            n = int(c["beads"])
            m = counts[k] if counts[k] is not None else int((t == k + 1).sum())
            if n > 1 and m:
                xx = _whole_chains(x[lo:lo + m], L, n)
                c_all.append(xx.mean(1))
                rg2.append(float(((xx - xx.mean(1, keepdims=True)) ** 2).sum(2).mean()))
            lo += m
        if c_all:
            coms.append(np.concatenate(c_all))
            taus.append(ts * dt)
    if len(coms) < 3:
        raise DPDError(f"{out}: chain diffusion needs at least three frames")
    coms_a, taus_a = np.array(coms), np.array(taus)
    if len(set(np.round(np.diff(taus_a), 9))) != 1:
        raise DPDError(f"{out}: the frames are not evenly spaced (a restart frame written twice?)")
    d = np.diff(coms_a, axis=0)
    d -= L * np.round(d / L)
    traj = np.concatenate([coms_a[:1], coms_a[:1] + np.cumsum(d, axis=0)])
    step = taus_a[1] - taus_a[0]
    n = len(traj)
    lags = sorted({max(1, int(round(f * (n - 1)))) for f in (0.1, 0.2, 0.3, 0.4, 0.5)})
    msd = [float(((traj[k:] - traj[:-k]) ** 2).sum(2).mean()) for k in lags]
    tl = np.array(lags) * step
    D = float((np.array(msd) * tl).sum() / (6 * (tl ** 2).sum()))
    rg2m = float(np.mean(rg2))
    run = float(taus_a[-1] - taus_a[0])
    return {"D_rc2_per_tau": D, "lags_tau": tl.tolist(), "msd_rc2": msd, "rg2_rc2": rg2m,
            "tau_diffusion": rg2m / D if D > 0 else float("inf"), "run_tau": run,
            "run_in_diffusion_times": run * D / rg2m if rg2m > 0 else float("nan"), "frames": n}


def growth(out: Path, grid: int = 32, cells: int = 8, shells: int = 2) -> list[dict]:
    """De-mixing against time, one row per frame: S on the box's lowest ``shells`` shells of wave vectors (|n|² =
    1, 2, …) and the spread (s.d.) of the type-1 fraction over cells³ blocks of the box. A mixed blend keeps both
    flat; a de-mixing one grows them."""
    out = Path(out)
    rec = json.loads((out / "dpd.json").read_text(encoding="utf-8"))
    dt = float(rec["blend"]["dt"])
    if grid % cells:
        raise DPDError("grid must be a multiple of cells")
    k = np.fft.fftfreq(grid, d=1.0 / grid)
    kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    n2 = np.rint(kx ** 2 + ky ** 2 + kz ** 2).astype(int)
    rows = []
    for ts, t, x, L in frames(out / "dpd.dump"):
        idx = np.floor(x / L * grid).astype(int) % grid
        r1 = np.zeros((grid,) * 3)
        r = np.zeros((grid,) * 3)
        np.add.at(r1, tuple(idx[t == 1].T), 1)
        np.add.at(r, tuple(idx.T), 1)
        s = np.abs(np.fft.fftn(r1 - r * (t == 1).mean())) ** 2 / len(t)
        b = grid // cells
        r1c = r1.reshape(cells, b, cells, b, cells, b).sum((1, 3, 5))
        rc = r.reshape(cells, b, cells, b, cells, b).sum((1, 3, 5))
        phi = r1c / np.maximum(rc, 1)
        rows.append({"tau": ts * dt, "S_low": [float(s[n2 == m].mean()) for m in range(1, shells + 1)],
                     "cell_sd": float(phi.std())})
    return rows


def rpa(q, phi: float, n_a: int, n_b: int, rg2_a: float, rg2_b: float, chi: float):
    """The incompressible-blend RPA (de Gennes): 1/S = 1/(φ N_A g_D(q²Rg_A²)) + 1/((1−φ) N_B g_D(q²Rg_B²)) − 2χ,
    per bead. Returns S, or NaN where the mixture is unstable (1/S ≤ 0)."""
    q = np.asarray(q, float)
    inv = (1 / (phi * n_a * debye(q ** 2 * rg2_a)) + 1 / ((1 - phi) * n_b * debye(q ** 2 * rg2_b)) - 2 * chi)
    return np.where(inv > 0, 1 / np.where(inv > 0, inv, 1.0), np.nan)


def spinodal_chi(phi: float, n_a: int, n_b: int) -> float:
    """χ at the spinodal, 1/(2φN_A) + 1/(2(1−φ)N_B)."""
    return 1 / (2 * phi * n_a) + 1 / (2 * (1 - phi) * n_b)


def blend_report(out: Path, start: float = 0.5, n_q: int = 6, dynamics: bool = False) -> dict:
    """S(q) of a two-component blend run against ideal mixing (χ = 0) and the RPA at the set χ, with the chains'
    Rg from the run, and the χ that the RPA would need to give each measured S (χ_fit). With ``dynamics``, also
    the chains' diffusion (``chain_diffusion``) and S and the composition spread against time (``growth``), which
    tell an equilibrium S from a blend still de-mixing. Writes result.json."""
    out = Path(out)
    rec = json.loads((out / "dpd.json").read_text(encoding="utf-8"))
    b = rec["blend"]
    comps = b["components"]
    if len(comps) != 2:
        raise DPDError("blend_report needs exactly two components")
    names = [c["name"] for c in comps]
    chi = b["chi"].get(f"{names[0]}-{names[1]}", b["chi"].get(f"{names[1]}-{names[0]}", 0.0))
    na, nb = int(comps[0]["beads"]), int(comps[1]["beads"])
    phi = float(comps[0]["fraction"])
    T = check_temperature(out)
    sq = structure_factor(out, start=start)
    rg2 = chain_rg2(out, start=start)
    rg2 = [r if r > 0 else 0.0 for r in rg2]
    keep = [i for i, v in enumerate(sq["modes"]) if v > 0][:n_q]    # shells that hold a wave vector of the box
    q = np.array(sq["q_shell"])[keep]
    S = np.array(sq["S"])[keep]
    modes = [int(sq["modes"][i]) for i in keep]
    ideal = rpa(q, phi, na, nb, rg2[0], rg2[1], 0.0)
    pred = rpa(q, phi, na, nb, rg2[0], rg2[1], chi)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi_fit = 0.5 * (1 / ideal - 1 / S)
    res = {"chi_bead": chi, "chiN": chi * math.sqrt(na * nb), "chi_spinodal": spinodal_chi(phi, na, nb),
           "phi": phi, "beads": [na, nb], "rg_rc": [math.sqrt(r) for r in rg2], "T": T, "frames": sq["frames"],
           "q": q.tolist(), "modes": modes, "S": S.tolist(), "S_ideal": ideal.tolist(), "S_rpa": pred.tolist(),
           "chi_fit": chi_fit.tolist(), "box": b["box"]}
    if dynamics:
        res["diffusion"] = chain_diffusion(out)
        res["growth"] = growth(out)
    (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res
